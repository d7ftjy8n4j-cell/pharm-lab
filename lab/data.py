"""Read-only SQLite provider. SQL and parameters are separate cache keys."""
from contextlib import closing
from pathlib import Path
import sqlite3

import pandas as pd
import streamlit as st

DB = Path(__file__).resolve().parents[1] / "data" / "teaching.sqlite3"


@st.cache_data(max_entries=128, show_spinner=False)
def _query(uri, version, sql, params):
    with closing(sqlite3.connect(uri, uri=True)) as connection:
        return pd.read_sql_query(sql, connection, params=params)


def query(sql, *params):
    return _query(DB.as_uri() + "?mode=ro", DB.stat().st_mtime_ns, sql, params)


def catalogue():
    herbs = query("SELECT DISTINCT herb FROM herb_compound ORDER BY herb")
    diseases = query("SELECT DISTINCT disease FROM disease_target ORDER BY disease")
    return herbs.herb.tolist(), diseases.disease.tolist()


def components(herb):
    return query("""
        SELECT c.*, (ob_pct >= 30 AND dl >= 0.18) AS passed
        FROM herb_compound h JOIN compound c USING(cid)
        WHERE h.herb = ? ORDER BY cid
    """, herb)


def reference_targets():
    return query("SELECT ref, fp, gene FROM reference_ligand JOIN ref_target USING(ref) ORDER BY ref,gene")


def disease_targets(disease):
    return query("SELECT gene,relevance FROM disease_target WHERE disease=? ORDER BY relevance DESC,gene", disease)


def ppi_evidence(min_score):
    return query("SELECT * FROM ppi WHERE score >= ? ORDER BY source,target", min_score)


def annotations():
    return query("SELECT * FROM term JOIN annotation USING(term_id) ORDER BY collection,term_id,gene")
