"""Regression tests for the NEB leaderboard's JSON-driven rendering
(scripts/export_neb_leaderboard.py -> data/ and docs/data/ ->
docs/ion-migration-neb.html). Confirms the reproducibility fix actually
holds: the page fetches real data rather than hardcoded rows, both shipped
JSON copies are identical, and every field the page's JavaScript reads
really exists in the JSON it reads it from.

Also covers the endpoint-structure relaxation error (Table 9) addition:
table.nebrmsdtable, its own 5-field data contract (ENDPOINT_RMSD_FIELDS),
and that the error path hides/flags both tables together, not just the
primary one.

Static/structural checks only -- does not execute a browser or JavaScript
(a headless-Chrome render was used separately, once, during development to
confirm actual DOM output; not re-run by this script). Run with:
python tests/test_neb_leaderboard_export.py (from Ion_migration_NEB/)
"""

import json
import re
import sys
from pathlib import Path

COMPONENT_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = COMPONENT_DIR.parent

COMPONENT_JSON = COMPONENT_DIR / "data" / "ion_migration_neb_leaderboard_summary.json"
DOCS_JSON = REPO_ROOT / "docs" / "data" / "ion_migration_neb_leaderboard_summary.json"
HTML_PAGE = REPO_ROOT / "docs" / "ion-migration-neb.html"

sys.path.insert(0, str(COMPONENT_DIR / "scripts"))
from export_neb_leaderboard import FP_ORDER as EXPECTED_FP_ORDER, FP_DISPLAY_NAMES

MODEL_NUMERIC_FIELDS = [
    "n_nonconverged", "n_total",
    "barrier_mae_full_eV", "barrier_rmse_full_eV",
    "barrier_mae_static_eV", "barrier_rmse_static_eV",
    "endpoint_energy_diff_mae_eV", "endpoint_energy_diff_rmse_eV",
    "endpoint_ranking_agreement_pct", "energy_profile_shape_agreement_pct",
]
# All 8 fields must exist in the JSON record; only the 6 the table actually
# renders as columns (map success, mean RMSD, max RMSD, and the 3 RMSD
# thresholds) need to appear in the page's JavaScript.
# endpoint_rmsd_n_converged_paths/n_endpoint_attempts are population-context
# fields kept in the JSON for anyone inspecting it directly, deliberately not
# rendered as their own table columns.
ENDPOINT_RMSD_FIELDS = [
    "endpoint_rmsd_n_converged_paths", "endpoint_rmsd_n_endpoint_attempts",
    "endpoint_rmsd_map_success_pct", "endpoint_rmsd_mean_angstrom", "endpoint_rmsd_max_angstrom",
    "endpoint_rmsd_lt_0_05_pct", "endpoint_rmsd_lt_0_10_pct", "endpoint_rmsd_lt_0_20_pct",
]
ENDPOINT_RMSD_RENDERED_FIELDS = [
    "endpoint_rmsd_map_success_pct", "endpoint_rmsd_mean_angstrom", "endpoint_rmsd_max_angstrom",
    "endpoint_rmsd_lt_0_05_pct", "endpoint_rmsd_lt_0_10_pct", "endpoint_rmsd_lt_0_20_pct",
]

results = []


def check(name, condition):
    results.append((name, bool(condition)))
    print(("PASS" if condition else "FAIL") + f"  {name}")


# -- 1. both files exist -----------------------------------------------------
check("1. component data/ leaderboard JSON exists", COMPONENT_JSON.exists())
check("1. docs/data/ leaderboard JSON (GitHub Pages copy) exists", DOCS_JSON.exists())

if COMPONENT_JSON.exists() and DOCS_JSON.exists():
    component_bytes = COMPONENT_JSON.read_bytes()
    docs_bytes = DOCS_JSON.read_bytes()

    # -- 2. byte-identical -----------------------------------------------------
    check("2. component and docs/ leaderboard JSON are byte-identical", component_bytes == docs_bytes)

    # -- 3. both valid JSON ------------------------------------------------------
    try:
        component_data = json.loads(component_bytes)
        docs_data = json.loads(docs_bytes)
        check("3. both files are valid JSON", True)
    except json.JSONDecodeError as e:
        check(f"3. both files are valid JSON (error: {e})", False)
        component_data = docs_data = None

    if component_data is not None:
        # -- 4. full leaderboard, correct order -----------------------------------
        check("4. fp_order has exactly 32 entries", len(component_data.get("fp_order", [])) == 32)
        check("4. models has exactly 32 records", len(component_data.get("models", [])) == 32)
        check("4. fp_order matches the canonical FP order",
              component_data.get("fp_order") == EXPECTED_FP_ORDER)
        model_keys = [m["fp_key"] for m in component_data.get("models", [])]
        check("4. every fp_order entry has a matching models record, no duplicates",
              model_keys == EXPECTED_FP_ORDER and len(model_keys) == len(set(model_keys)))
        check("4. model display names agree with the exporter",
              all(m.get("display_name") == FP_DISPLAY_NAMES.get(m["fp_key"])
                  for m in component_data.get("models", [])))
        check("4. each model accounts for all 154 paths",
              all(m.get("n_total") == 154 for m in component_data.get("models", [])))

        # -- 5. every model record carries every field the page's JS reads -------
        all_fields_present = all(
            all(field in m for field in MODEL_NUMERIC_FIELDS) and "display_name" in m
            for m in component_data.get("models", [])
        )
        check("5. every model record has all fields the page's JS reads (fp_key, display_name, "
              "and the 10 numeric metric fields)", all_fields_present)

        # -- 5b. endpoint-RMSD fields (Table 9 leaderboard addition) --------------
        rmsd_fields_present = all(
            all(field in m for field in ENDPOINT_RMSD_FIELDS)
            for m in component_data.get("models", [])
        )
        check("5b. every model record has all 8 endpoint-RMSD fields (6 rendered columns + 2 "
              "population-context fields) the RMSD table's JS reads", rmsd_fields_present)
        check("5b. endpoint_rmsd_metric_columns is present and describes all 8 fields",
              set(component_data.get("endpoint_rmsd_metric_columns", {}).keys()) == set(ENDPOINT_RMSD_FIELDS))
        # The primary leaderboard's original 10 fields must be untouched by
        # this addition -- confirmed by their continued presence with no
        # field renamed/removed (a byte-for-byte value check against a
        # pre-change snapshot is done separately, outside this test, since
        # this test has no access to the pre-change file).
        check("5b. primary leaderboard's metric_columns dict is unaffected (still exactly 10 entries)",
              len(component_data.get("metric_columns", {})) == 10)

# -- 6. the HTML page fetches the JSON and builds rows from it, rather than --
#      shipping hardcoded scientific rows --------------------------------------
if HTML_PAGE.exists():
    html = HTML_PAGE.read_text()

    check("6. page fetches data/ion_migration_neb_leaderboard_summary.json at runtime",
          "fetch('data/ion_migration_neb_leaderboard_summary.json'" in html)

    # The static markup's <tbody> for table.nebtable must be empty -- rows are
    # only ever inserted by JS, never duplicated as hardcoded <tr> markup.
    m = re.search(r'<table class="dt nebtable">.*?<tbody>\s*</tbody>', html, re.S)
    check("6. table.nebtable's static <tbody> is empty (no hardcoded rows shipped in the HTML)",
          m is not None)

    # Same for the new endpoint-RMSD table.
    m_rmsd = re.search(r'<table class="dt nebrmsdtable">.*?<tbody>\s*</tbody>', html, re.S)
    check("6b. table.nebrmsdtable's static <tbody> is empty (no hardcoded rows shipped in the HTML)",
          m_rmsd is not None)

    # No literal FP-specific numeric leaderboard values (data-val="...") should
    # appear anywhere in the static markup outside the <script> block itself --
    # a resurfacing of hardcoded rows would show up here.
    body_only = re.sub(r"<script\b[^>]*>.*?</script>", "", html, flags=re.S | re.I)
    check("6. no data-val attributes remain in the static markup (rows are JS-only)",
          "data-val=" not in body_only)

    # -- 7. every JSON field name the JS reads is present in the JS source ------
    # The page also contains an early theme script.
    scripts = re.findall(r"<script\b[^>]*>(.*?)</script>", html, re.S | re.I)
    script = next((block for block in scripts if "function buildLeaderboardRows" in block), "")
    fields_referenced = all(f"'{field}'" in script or f'"{field}"' in script or f".{field}" in script
                             for field in MODEL_NUMERIC_FIELDS)
    check("7. every model numeric field name is referenced in the page's JavaScript "
          "(rendering can't silently drop a column)", fields_referenced)
    check("7. fp_key and display_name are referenced in the page's JavaScript",
          ("fp_key" in script) and ("display_name" in script))
    rmsd_fields_referenced = all(f".{field}" in script or f"'{field}'" in script or f'"{field}"' in script
                                  for field in ENDPOINT_RMSD_RENDERED_FIELDS)
    check("7b. every rendered endpoint-RMSD field name (map success, mean/max RMSD) is referenced "
          "in the page's JavaScript", rmsd_fields_referenced)
    check("7b. buildEndpointRmsdRows is defined and wired into DOMContentLoaded",
          "function buildEndpointRmsdRows" in script and "buildEndpointRmsdRows(tbl, data)" in script)

    # -- 8. fixed direction arrows and legend are still present ------------------
    check("8. fixed lower-is-better / higher-is-better arrow legend is still present",
          ("lower is better" in html) and ("higher is better" in html))
    # Scoped per table (a second table adds its own data-dir headers, so the
    # old whole-page total of 6 is no longer the right invariant to check).
    neb_thead = re.search(r'<table class="dt nebtable">.*?</thead>', html, re.S)
    rmsd_thead = re.search(r'<table class="dt nebrmsdtable">.*?</thead>', html, re.S)
    check("8. table.nebtable still has exactly 6 <th data-dir=...> headers",
          neb_thead is not None and len(re.findall(r'<th data-dir="(?:low|high)"', neb_thead.group(0))) == 6)
    check("8b. table.nebrmsdtable has exactly 5 <th data-dir=...> headers (map success, mean/max "
          "RMSD, and 3 RMSD thresholds)",
          rmsd_thead is not None and len(re.findall(r'<th data-dir="(?:low|high)"', rmsd_thead.group(0))) == 5)

    # -- 8c. endpoint-RMSD section is a tab (Phase Stability's switchTab pattern), --
    #        not a <details>/<summary> collapsible -------------------------------
    without_toc = re.sub(r'<details id="toc"[^>]*>.*?</details>', "", body_only, flags=re.S)
    check("8c. only the table of contents may use a collapsible panel",
          "<details" not in without_toc and "<summary" not in without_toc)
    check("8c. switchTab is defined, mirroring Phase Stability's own tab-switching function",
          "function switchTab(id, btn)" in script)
    check("8c. a tab-bar exists with a Leaderboard tab and an Endpoint-structure relaxation "
          "error tab", ('<div class="tab-bar">' in html)
          and ("switchTab('leaderboard',this)" in html) and ("switchTab('rmsd',this)" in html))
    tab_rmsd_panel = re.search(r'<div id="tab-rmsd" class="tab-panel">.*?</section>', html, re.S)
    check("8c. tab-rmsd panel exists and contains table.nebrmsdtable",
          tab_rmsd_panel is not None and 'class="dt nebrmsdtable"' in tab_rmsd_panel.group(0))
    check("8c. caption inside the RMSD tab is the short one-liner, not the old long paragraph",
          tab_rmsd_panel is not None
          and "Restricted to full FP-NEB converged paths." in tab_rmsd_panel.group(0)
          and "neb_status.neb_converged == true" not in tab_rmsd_panel.group(0))
    check("8c. the hyphenated heading 'Endpoint-structure relaxation error' is used (matching "
          "the manuscript's Table 9 wording), not the old unhyphenated form",
          "Endpoint-structure relaxation error" in html
          and "Endpoint structure relaxation error" not in html)
    tab_leaderboard_panel = re.search(
        r'<div id="tab-leaderboard" class="tab-panel active">.*?<table class="dt nebtable">', html, re.S)
    check("8c. the primary leaderboard table now lives inside tab-leaderboard, active by default",
          tab_leaderboard_panel is not None)

    # -- 9. error handling: a visible error path exists, not a silent fallback --
    check("9. page defines a visible error-display path for a failed fetch",
          "showLeaderboardError" in script and 'leaderboard-status' in html)
    error_handler = script.partition("function showLeaderboardError")[2].partition("window.addEventListener")[0]
    check("9b. the error path flags both tables and hides their rows",
          "rmsd-leaderboard-status" in body_only and "rmsd-leaderboard-status" in error_handler
          and "table.nebtable" in error_handler and "table.nebrmsdtable" in error_handler
          and "display = 'none'" in error_handler)
else:
    check("6-9. docs/ion-migration-neb.html exists", False)


# -- summary ------------------------------------------------------------------
n_pass = sum(1 for _, ok in results if ok)
print(f"\n{n_pass}/{len(results)} checks passed")
if n_pass != len(results):
    print("FAILURES:")
    for name, ok in results:
        if not ok:
            print("  -", name)
    sys.exit(1)
sys.exit(0)
