#!/usr/bin/env python3
"""Fetch the p9 package and the base job of p9-candidate-des at a pinned commit.

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.

job_chen.py reuses the published v0.1.0 code unchanged. In the repository the
files already sit next to job_chen.py and nothing is fetched. In a bare copy
of this folder they are fetched from GitHub at commit COMMIT into ./base/.
"""
import io
import os
import sys
import time
import urllib.request
import zipfile

COMMIT = "1c672982ec607d700f3ea01b40f4132bff48767f"
URLS = (
    "https://codeload.github.com/munimtechnologies/p9-candidate-des/zip/" + COMMIT,
    "https://github.com/munimtechnologies/p9-candidate-des/archive/" + COMMIT + ".zip",
)
WANT = ("job.py", "test_p9.py", "p9/__init__.py", "p9/sky.py", "p9/orbit.py", "p9/lm.py",
        "p9/link.py", "p9/inject.py", "p9/thermal.py", "p9/grade.py")


def download():
    last = None
    for attempt in range(4):
        for url in URLS:
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "p9-candidate-des/0.2 fetch"})
                with urllib.request.urlopen(req, timeout=300) as r:
                    return r.read()
            except Exception as e:  # retry other URL, then back off
                last = e
                print("download failed (%s): %s" % (url, e), flush=True)
        time.sleep(10 * (attempt + 1))
    raise RuntimeError("could not download p9-candidate-des at %s: %s" % (COMMIT, last))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    if os.path.isdir(os.path.join(here, "p9")) and os.path.exists(os.path.join(here, "job.py")):
        print("p9 package already present next to job_chen.py; nothing to fetch")
        return 0
    dest = os.path.join(here, "base")
    z = zipfile.ZipFile(io.BytesIO(download()))
    names = z.namelist()
    prefix = names[0].split("/")[0] + "/"
    for rel in WANT:
        blob = z.read(prefix + rel)
        path = os.path.join(dest, *rel.split("/"))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(blob)
        print("fetched %s (%d bytes) from commit %s" % (rel, len(blob), COMMIT[:7]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
