"""Write tab-separated tables to PATH.tmp and rename them to PATH on success, and read them back."""
from contextlib import contextmanager
import csv
from pathlib import Path
import re


@contextmanager
def open_table(path, fields):
    """Yield a DictWriter for PATH with the header already written."""
    tmp = Path(f"{path}.tmp")
    with tmp.open("w") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        yield writer
    tmp.replace(path)


def write_table(path, fields, rows, notes=None):
    """Write a table of FIELDS and ROWS. With NOTES ({"WORDS": description}), those whose first word is
    the file name or a column in FIELDS come first as ## lines, descriptions aligned, and the header
    line starts with #."""
    tmp = Path(f"{path}.tmp")
    with tmp.open("w") as handle:
        if notes:
            notes = {k: v for k, v in notes.items() if k.split()[0] in (path.name, *fields)}
            width = max(map(len, notes)) + 3
            handle.writelines(f"##{k:<{width}}{v}\n" for k, v in notes.items())
            handle.write("#")
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    tmp.replace(path)


def read_table(path):
    """Return the notes ({"WORDS": description}), the fields and the rows (dicts) of a table from write_table."""
    notes = {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith("##"):
                fields = line.removeprefix("#").rstrip("\n").split("\t")
                break
            words, text = re.fullmatch(r"##(.+?) {3,}(.*)", line.rstrip("\n")).groups()
            notes[words] = text
        return notes, fields, [dict(zip(fields, r)) for r in csv.reader(handle, delimiter="\t")]
