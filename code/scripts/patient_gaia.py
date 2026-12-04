"""Patient Gaia queries for newstars (2 December 2026).

During the Gaia DR4 changeover (from about 11:20 on 2 Dec) ESA's TAP service answered intermittently and the
Heidelberg mirror refused DR3 queries (HTTP 400/503). The package (`newstars.catalogs._gaia_query`) tries each server
with 2 retries and then raises "Gaia archive unavailable"; the stress test then loses its image source fit and ends
DOUBTFUL for that reason alone. Like converged_stage._patient_cutouts for TESScut, this wrapper only repeats the
request: after a failure of every server it waits 20, 40, 60, 120, 180, 240 and 300 s (about 16 min in all) and tries
again. The query and the use of its answer are unchanged.

Installed at worker start-up by scripts/v02log_site/sitecustomize.py (all runs with NEWSTARS_QLP_V02=1).
"""
from __future__ import annotations

import os
import time

WAITS = (20, 40, 60, 120, 180, 240, 300)

# Logged-in queries (added 2 Dec 2026, DR4 day): ESA's TAP queues anonymous users together ("User (anonymous) has reached
# the maximum number of jobs allowed per user in the queue (50)"); a logged-in user has a queue of their own. The
# credentials stay in the user's home folder (~/.config/esa_gaia/credentials, mode 600; lines "username=..." and
# "password=..."), never in the project. Without that file, nothing changes.
ESA_LOGIN = "https://gea.esac.esa.int/tap-server/login"
ESA_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
CRED = os.path.expanduser("~/.config/esa_gaia/credentials")
_SESSION: dict = {}


def _session():
    import requests

    if "s" in _SESSION:
        return _SESSION["s"]
    if not os.path.exists(CRED):
        return None
    kv = {}
    for line in open(CRED):
        if "=" in line:
            k, v = line.split("=", 1)
            kv[k.strip()] = v.rstrip("\n")
    s = requests.Session()
    s.headers["User-Agent"] = "generic-archive-client/1.0"
    r = s.post(ESA_LOGIN, data={"username": kv.get("username", ""), "password": kv.get("password", "")}, timeout=60)
    if r.status_code != 200 or not s.cookies:
        _SESSION["s"] = None              # do not retry a failed login in this process
        return None
    _SESSION["s"] = s
    return s


def _logged_in_query(query: str):
    import io

    import pandas as pd

    s = _session()
    if s is None:
        raise RuntimeError("Gaia archive unavailable: no ESA login")
    r = s.post(ESA_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}, timeout=180)
    text = r.text.lstrip()
    if r.status_code != 200 or text.startswith("<"):
        raise RuntimeError(f"Gaia archive unavailable: ESA (logged in) answered HTTP {r.status_code}")
    return pd.read_csv(io.StringIO(text))


def install() -> None:
    from newstars import catalogs

    if getattr(catalogs._gaia_query, "_patient", False):
        return
    base = catalogs._gaia_query

    def _gaia_query(query: str):
        for k in range(len(WAITS) + 1):
            try:
                if os.path.exists(CRED):
                    try:
                        return _logged_in_query(query)
                    except RuntimeError:
                        pass                    # fall back to the anonymous route below
                return base(query)
            except RuntimeError as exc:
                if "Gaia archive unavailable" not in str(exc) or k == len(WAITS):
                    raise
                time.sleep(WAITS[k])

    _gaia_query._patient = True
    catalogs._gaia_query = _gaia_query
