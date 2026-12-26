from pathlib import Path
import hashlib
import json
import sys
from datetime import datetime, timezone


def sha256(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for chunk in iter(
            lambda: handle.read(8 * 1024 * 1024), b""
        ):
            digest.update(chunk)

    return digest.hexdigest()


def verify_manifest(manifest):
    manifest = Path(manifest)
    records = []

    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue

        expected, filename = line.split(maxsplit=1)
        filename = filename.strip().lstrip("*")

        candidates = [
            Path(filename),
            manifest.parent / filename
        ]

        path = next(
            (p for p in candidates if p.is_file()),
            None
        )

        if path is None:
            raise FileNotFoundError(filename)

        actual = sha256(path)

        record = {
            "path": str(path),
            "expected": expected,
            "actual": actual,
            "passed": actual.lower() == expected.lower()
        }

        records.append(record)

        if not record["passed"]:
            raise RuntimeError(
                f"Checksum mismatch: {path}"
            )

        print(f"PASS: {path}")

    if not records:
        raise RuntimeError(
            f"Empty manifest: {manifest}"
        )

    return records


def main():
    output = Path(sys.argv[1])
    manifests = sys.argv[2:]
    records = []

    for manifest in manifests:
        records.extend(verify_manifest(manifest))

    report = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "status": "PASS",
        "files_verified": len(records),
        "records": records
    }

    output.parent.mkdir(
        parents=True, exist_ok=True
    )

    temporary = output.with_suffix(".tmp")
    temporary.write_text(
        json.dumps(report, indent=2) + "\n"
    )
    temporary.replace(output)


if __name__ == "__main__":
    main()
