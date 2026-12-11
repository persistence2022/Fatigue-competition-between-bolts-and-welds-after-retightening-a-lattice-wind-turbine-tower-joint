import argparse
import csv
from hashlib import file_digest, sha256 as new_hash
from pathlib import Path, PurePosixPath
from shutil import copyfile, copytree, copyfileobj

ROOT = Path(__file__).resolve().parent


def sha256(path):
    if isinstance(path, tuple):
        digest = new_hash()
        for part in path:
            with part.open('rb') as stream:
                for block in iter(lambda: stream.read(1048576), b''):
                    digest.update(block)
        return digest.hexdigest()
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def collect():
    records = {}
    for group in ('Inputs', 'Derived'):
        expected = set()
        index = ROOT / 'Data_catalog' / (group + '.csv')
        with index.open(encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream):
                rel = PurePosixPath(row['path'])
                key = Path(rel)
                source = (ROOT / group / key).resolve()
                if row['package_path'] != group + '/' + rel.as_posix():
                    raise ValueError(row['package_path'])
                if key.is_absolute() or '..' in key.parts or not source.is_relative_to(ROOT / group):
                    raise ValueError(key)
                if key in records:
                    raise ValueError(f'Duplicate entry for {key}')
                if rel.as_posix() == 'loading/inputs/section_records.zip' and not source.is_file():
                    source = tuple(source.with_name(source.name + '.part' + str(i)) for i in range(1, 5))
                    if any(p.is_symlink() or not p.is_file() for p in source):
                        raise ValueError(key)
                    expected.update(p.relative_to(ROOT / group) for p in source)
                else:
                    expected.add(key)
                if sha256(source) != row['sha256']:
                    raise ValueError(f'Unexpected content in {key}')
                records[key] = (group, source, row['sha256'])
        if {p.relative_to(ROOT / group) for p in (ROOT / group).rglob('*') if p.is_file()} != expected:
            raise ValueError(f'Contents differ from the {group} catalogue')
    return records


def prepare(destination, records, use_results):
    destination = destination.resolve()
    if destination.is_relative_to(ROOT) or destination.exists():
        raise ValueError('Choose a new directory outside the archive')
    destination.parent.mkdir(parents=True, exist_ok=True)
    copytree(ROOT / 'Code', destination)
    copyfile(ROOT / 'Exhibit_index.csv', destination / 'Exhibit_index.csv')
    for key, (group, source, digest) in records.items():
        dest = destination / key
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists():
            raise ValueError(f'File collision at {key}')
        if group == 'Inputs' or use_results:
            if isinstance(source, tuple):
                with dest.open('xb') as output:
                    for point in source:
                        with point.open('rb') as stream:
                            copyfileobj(stream, output)
            else:
                copyfile(source, dest)
            if sha256(dest) != digest:
                raise OSError(dest)
    return destination


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Verify archived inputs and derived results.')
    parser.parse_args()
    data = collect()
    for group in ('Inputs', 'Derived'):
        print(group, sum(r[0] == group for r in data.values()))

