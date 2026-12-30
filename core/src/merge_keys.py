"""Merge the sorted fixed-width records produced by the reverse enumeration."""
import argparse
from heapq import merge
from itertools import groupby
from pathlib import Path
import struct


def records(path):
    with path.open("rb") as src:
        while chunk := src.read(1 << 17):
            for (key,) in struct.iter_unpack("=Q", chunk):
                yield key


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("shards", nargs="+", type=Path)
    args = cli.parse_args()
    count = 0
    with args.output.open("wb") as out:
        buffer = bytearray()
        for key, _ in groupby(merge(*(records(p) for p in args.shards))):
            buffer.extend(struct.pack("=Q", key))
            count += 1
            if len(buffer) >= 1 << 17:
                out.write(buffer)
                buffer.clear()
        out.write(buffer)
    print(count)


if __name__ == "__main__":
    main()
