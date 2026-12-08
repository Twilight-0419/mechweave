"""Bounded, content-addressed storage under a trusted operator's local root."""

import os
from pathlib import Path
import re
import stat
from tempfile import NamedTemporaryFile

from .contracts import ToolIssue


MAX_RECORD_BYTES = 8 * 1024 * 1024
BUCKETS = {"sessions", "candidates", "generated", "audit", "exports"}
NAME = re.compile(r"(?:[a-f0-9]{32}|[a-f0-9]{64})\.(?:json|svg|cdxml)")


def linked(info):
    return stat.S_ISLNK(info.st_mode) or bool(
        getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    )


class LocalStore:
    def __init__(self, directory):
        self.root = Path(directory).expanduser().resolve()

    def path(self, bucket, name):
        if bucket not in BUCKETS or not NAME.fullmatch(name):
            raise ToolIssue("unsafe_storage_path", "Use a local artifact identifier.")
        return self.root / bucket / name

    def check(self, path):
        for directory in (self.root, path.parent):
            try:
                info = directory.lstat()
            except FileNotFoundError:
                continue
            if linked(info) or not stat.S_ISDIR(info.st_mode) or directory.resolve() != directory:
                raise ToolIssue("unsafe_storage_path", "The runtime directory must not use linked storage.")
        try:
            info = path.lstat()
        except FileNotFoundError:
            return None
        if linked(info) or not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise ToolIssue("unsafe_storage_path", "The artifact must be an ordinary unlinked local file.")
        return info

    def read(self, bucket, name, *, limit=MAX_RECORD_BYTES):
        path = self.path(bucket, name)
        info = self.check(path)
        if info is None:
            raise FileNotFoundError
        flags = os.O_RDONLY | getattr(os, "O_BINARY", 0) | getattr(os, "O_NOFOLLOW", 0)
        flags |= getattr(os, "O_NONBLOCK", 0)
        with os.fdopen(os.open(path, flags), "rb") as source:
            opened = os.fstat(source.fileno())
            current = self.check(path)
            if (not stat.S_ISREG(opened.st_mode) or opened.st_nlink != 1 or current is None
                    or not os.path.samestat(info, opened) or not os.path.samestat(current, opened)):
                raise ToolIssue("unsafe_storage_path", "The artifact changed during access.")
            data = source.read(limit + 1)
        if len(data) > limit:
            raise ToolIssue("storage_size", "The local artifact exceeds the read limit.")
        return data

    def write(self, bucket, name, data):
        if len(data) > MAX_RECORD_BYTES:
            raise ToolIssue("storage_size", "The local artifact exceeds the write limit.")
        path = self.path(bucket, name)
        if self.check(path) is not None:
            return self.check_existing(bucket, name, data)
        path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        self.check(path)
        # Publish a fully written file without replacing an existing artifact.
        temp = NamedTemporaryFile(dir=path.parent, delete=False)
        scratch = Path(temp.name)
        try:
            with temp:
                temp.write(data)
            self.check(path)
            try:
                os.link(scratch, path)
            except FileExistsError:
                self.check_existing(bucket, name, data)
        finally:
            scratch.unlink(missing_ok=True)

    def check_existing(self, bucket, name, data):
        if data != self.read(bucket, name):
            raise ToolIssue("artifact_integrity", "An existing artifact has different contents.")
