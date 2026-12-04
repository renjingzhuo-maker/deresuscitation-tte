"""Centralized path and resource configuration for the deresuscitation TTE pipeline.

Set environment variables before running the pipeline:
    MIMIC_DIR   Path to MIMIC-IV v3.1 root directory (containing hosp/ and icu/)
    AUMC_DIR    Path to AmsterdamUMCdb v1.0.2 directory (containing admissions.csv, etc.)
    EICU_DIR    Path to eICU-CRD v2.0 directory (containing patient.csv.gz, etc.)
    WORK_DIR    Output directory for DuckDB caches, results, and figures (default: ./work)
"""

import os
from pathlib import Path
import duckdb

WORK_DIR = Path(os.environ.get("WORK_DIR", Path(__file__).resolve().parent / "work"))
CACHE_DIR = WORK_DIR / "cache"
TMP_DIR = CACHE_DIR / "duckdb_tmp"
RESULTS_DIR = WORK_DIR / "results"
FIGURES_DIR = WORK_DIR / "figures"

DUCKDB_MEMORY_LIMIT = os.environ.get("DUCKDB_MEMORY_LIMIT", "6GB")
DUCKDB_THREADS = int(os.environ.get("DUCKDB_THREADS", "4"))


def ensure_dirs():
    for d in (CACHE_DIR, TMP_DIR, RESULTS_DIR, FIGURES_DIR):
        d.mkdir(parents=True, exist_ok=True)


def require_dir(env_var: str) -> str:
    val = os.environ.get(env_var, "").strip()
    if not val:
        raise EnvironmentError(
            f"Environment variable {env_var} is not set. "
            f"Export {env_var}=/path/to/dataset before running this script."
        )
    p = Path(val)
    if not p.exists():
        raise FileNotFoundError(f"{env_var} directory not found: {p}")
    return p.as_posix().rstrip("/") + "/"


def open_db(name: str, read_only: bool = False) -> duckdb.DuckDBPyConnection:
    ensure_dirs()
    con = duckdb.connect(str(CACHE_DIR / name), read_only=read_only)
    if not read_only:
        con.execute(f"PRAGMA temp_directory='{TMP_DIR.as_posix()}'")
    con.execute(f"PRAGMA memory_limit='{DUCKDB_MEMORY_LIMIT}'")
    con.execute(f"PRAGMA threads={DUCKDB_THREADS}")
    return con
