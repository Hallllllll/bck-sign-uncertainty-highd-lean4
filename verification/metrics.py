"""Read GNU time -v measurements from the release-check directory."""
import csv
from decimal import Decimal
from pathlib import Path
import sys


def parse_time(path):
    lines = path.read_text().splitlines()
    def field(label):
        return next(line.strip()[len(label):].strip()
                    for line in lines if line.strip().startswith(label))
    elapsed = field("Elapsed (wall clock) time (h:mm:ss or m:ss):")
    seconds = Decimal(0)
    for component in elapsed.split(":"):
        seconds = 60 * seconds + Decimal(component)
    return (seconds, Decimal(field("User time (seconds):")),
            Decimal(field("System time (seconds):")),
            int(field("Maximum resident set size (kbytes):")), int(field("Exit status:")))


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    rows = list(csv.reader((directory / "status.tsv").open(), delimiter="\t"))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["operation", "wall_s", "user_s", "system_s", "peak_RSS_KiB", "exit"])
    for op, status in rows:
        stats = parse_time(directory / (op + ".time"))
        if stats[-1] != int(status):
            raise ValueError(f"Exit status mismatch in {op}")
        writer.writerow([op, *stats])
