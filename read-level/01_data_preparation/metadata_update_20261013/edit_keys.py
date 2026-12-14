# ------------------------------------------------------------------------------
# edit_keys.py
# Purpose: Rename the sample key BNg14 to ENCE16_BNg14 inside data tables
#          (whole token only), keeping a backup of each file.
# Inputs:  Table paths as arguments, relative to $COCKLE_ROOT.
# Outputs: Edited tables in place; backups in
#          logs/metadata_update_20261013/originals/.
# Run:     cd "$COCKLE_ROOT" && python <repo>/read-level/01_data_preparation/metadata_update_20261013/edit_keys.py <table> ...
# ------------------------------------------------------------------------------
"""Replace the sample key BNg14 with ENCE16_BNg14 in data tables (whole token only),
backing each file up under logs/metadata_update_20261013/originals/<path> first."""
import re, shutil, sys
from pathlib import Path
TOK = re.compile(r"(?<![A-Za-z0-9_])BNg14(?![A-Za-z0-9])")
BK = Path("logs/metadata_update_20261013/originals")
for f in sys.argv[1:]:
    p = Path(f); txt = p.read_text()
    n = len(TOK.findall(txt))
    if not n:
        print(f"no token: {f}"); continue
    dst = BK / p; dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.exists():
        shutil.copy2(p, dst)
    p.write_text(TOK.sub("ENCE16_BNg14", txt))
    print(f"{n:5d}  {f}")
