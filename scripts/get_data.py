"""Download (or verify a local copy of) the official SPARC Rotmod_LTG.zip."""
import argparse
import hashlib
import io
import urllib.request
import zipfile
from pathlib import Path

URL = "https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1"
MD5 = "e4c8b92766026770ed35e5889064e12b"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--zip", help="use an already downloaded zip")
    p.add_argument("--out", default="data/rotmod")
    args = p.parse_args()
    blob = Path(args.zip).read_bytes() if args.zip else urllib.request.urlopen(URL, timeout=60).read()
    if hashlib.md5(blob).hexdigest() != MD5:
        raise SystemExit("Checksum mismatch: not the expected Rotmod_LTG.zip")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    count = 0
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        for member in archive.namelist():
            name = Path(member).name  # flatten; ignores any directory parts
            if name.endswith("_rotmod.dat"):
                (out / name).write_bytes(archive.read(member))
                count += 1
    print(f"Verified checksum; extracted {count} galaxies to {out}")


if __name__ == "__main__":
    main()
