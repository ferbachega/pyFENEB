"""Download the data of the 2026 FENEB convergence paper from Zenodo and unpack it here.

    python3 fetch_data.py [--only systems|analysis] [--from DIR]

FENEB_convergence_2026_systems.zip  -> systems/ (14 systems: system.pkl, initial band, protocol.json) and
                               sources/ (large topology and structure files of the system builds)
FENEB_convergence_2026_analysis.zip -> archive/ (the article's analysis archive: histories, umbrella and BAR
                               estimates, analysis scripts, rebuild.sh)

The record and the checksums are in data.json. --from DIR uses zip files already downloaded to DIR.
Every file is checked against its SHA-256 before it is unpacked. Pickled systems should be loaded only
from this trusted source.
"""
import argparse
import hashlib
import json
import os
import shutil
import sys
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--only", choices=("systems", "analysis"))
    parser.add_argument("--from", dest="source", help="folder with the zip files already downloaded")
    args = parser.parse_args(argv)
    info = json.load(open(os.path.join(HERE, "data.json")))
    if info["record"] == "PENDING" and not args.source:
        sys.exit("The Zenodo record is not public yet; use --from with the zip files.")
    downloads = os.path.join(HERE, "downloads")
    os.makedirs(downloads, exist_ok=True)
    for name, item in info["files"].items():
        if args.only and args.only not in name:
            continue
        path = os.path.join(args.source or downloads, name)
        if not os.path.exists(path) or sha256(path) != item["sha256"]:
            if args.source:
                sys.exit("{} missing or with a different checksum".format(path))
            url = "https://zenodo.org/records/{}/files/{}?download=1".format(info["record"], name)
            print("downloading", url)
            with urllib.request.urlopen(url) as response, open(path + ".part", "wb") as handle:
                shutil.copyfileobj(response, handle)
            os.replace(path + ".part", path)
        if sha256(path) != item["sha256"]:
            sys.exit("checksum mismatch: {}".format(name))
        target = os.path.join(HERE, item["extract"])
        with zipfile.ZipFile(path) as archive:
            for member in archive.namelist():          # . no absolute paths or ".." in the archive
                if member.startswith("/") or ".." in member.split("/"):
                    sys.exit("unsafe path in {}: {}".format(name, member))
            archive.extractall(target)
        print("{}: checked and unpacked into {}".format(name, os.path.relpath(target, HERE)))


if __name__ == "__main__":
    main()
