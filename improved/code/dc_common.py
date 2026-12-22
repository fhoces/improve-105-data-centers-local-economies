"""Shared settings for the scripts: facility type groups and status rules (page numbers are those of
the PDF of NBER WP 35194, September 2026 revision)."""
import sys

# Footnote 2 (PDF p. 6) and Appendix A.3 (PDF p. 31). Values are compared after
# lower-casing and stripping; the DCKB's exact spellings are not known here (switch in the README).
SCALE_TYPES = {"wholesale", "powered shell", "hyperscale"}
TRADITIONAL_TYPES = {"retail", "telco", "interconnect", "hosting", "cloud", "reseller", "small reseller",
                     "system integrator"}
# Appendix A.3 (PDF p. 31): operational and not operational facilities stay; planned, under construction, land held
# and cryptocurrency go.
KEEP_STATUS = {"operational", "not operational"}
DROP_STATUS = {"planned", "under construction", "under-construction", "land held", "land-held"}
CRYPTO_WORDS = ("crypto",)
US_NAMES = {"united states", "usa", "us", "u.s.", "united states of america"}

FIRST_YEAR = 1995
LAST_YEAR = 2023


def norm(s):
    return str(s).strip().lower() if s is not None else ""


def note(msg):
    """Rows left out for a reason other than the paper's own rules are counted on stderr, never dropped in silence."""
    print("note: " + msg, file=sys.stderr)


def note_unknown_labels(fac):
    """Name type and status labels that match no known label: such facilities would fall out of the counts."""
    for col, known in (("type", SCALE_TYPES | TRADITIONAL_TYPES), ("status", KEEP_STATUS | DROP_STATUS)):
        lab = fac[col].map(norm)
        bad = lab[~lab.isin(known) & ~lab.str.contains("crypto")]
        if len(bad):
            note(f"{len(bad)} facilities with a {col} label not in dc_common.py: {sorted(set(bad))}")


def is_crypto(row):
    """A facility counts as cryptocurrency if its type or an optional 'crypto' column says so."""
    if any(w in norm(row.get("type", "")) for w in CRYPTO_WORDS):
        return True
    v = row.get("crypto", 0)
    try:
        return bool(int(v))
    except (TypeError, ValueError):
        return norm(v) in {"yes", "true", "y"}
