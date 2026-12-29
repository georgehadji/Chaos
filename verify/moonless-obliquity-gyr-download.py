"""Study moonless-obliquity-gyr: fetch the archives of the panel from Zenodo record 4299102 (CC BY 4.0) and check their MD5.

    python verify/moonless-obliquity-gyr-download.py data/moonless-obliquity-gyr [id ...]

Resumes partial files; a file that is complete and has the MD5 of the record is not fetched again. Four connections.
"""
import hashlib
import json
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RECORD = "https://zenodo.org/api/records/4299102"
# first 32 of shuffle(StableRNG(174), sorted ids), drawn before any archive was fetched
PANEL = [-1150, -1115, -915, -850, -785, -715, -615, -585, -515, -450, -385, -285, -215, -25, -15, 15,
         115, 250, 285, 315, 350, 415, 485, 585, 675, 685, 850, 985, 1015, 1075, 1085, 1150]


def fetch(job):
    path, size, md5 = job
    part = path.with_suffix(".part")
    if not path.exists():
        for _ in range(20):          # curl resumes with -C -; the server closes long transfers
            if part.exists() and part.stat().st_size >= size:
                break
            subprocess.run(["curl", "-sfL", "--retry", "5", "--speed-limit", "1000", "--speed-time", "60", "-C", "-",
                            "-o", str(part), f"{RECORD}/files/{path.name}/content"])
        if not part.exists():
            return path.name, False
        with open(part, "rb") as f:
            if hashlib.file_digest(f, "md5").hexdigest() != md5:
                return path.name, False
        part.rename(path)
    return path.name, path.stat().st_size == size


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    ids = [int(a) for a in sys.argv[2:]] or PANEL
    with urllib.request.urlopen(RECORD) as r:
        files = {f["key"]: f for f in json.load(r)["files"]}
    names = [f"solarsystem_{'m' if i < 0 else 'p'}{abs(i)}.bin" for i in ids]
    jobs = [(out / n, files[n]["size"], files[n]["checksum"].removeprefix("md5:")) for n in names]
    with ThreadPoolExecutor(4) as pool:
        bad = []
        for name, ok in pool.map(fetch, jobs):
            print(name, "ok" if ok else "FAILED", flush=True)
            if not ok:
                bad.append(name)
    sys.exit(f"{len(bad)} files failed: {bad}" if bad else 0)


if __name__ == "__main__":
    main()
