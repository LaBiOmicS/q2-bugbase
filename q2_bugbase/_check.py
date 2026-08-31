import sys
from q2_bugbase._bugbase import _load_official_bugbase_db

def check_environment() -> bool:
    """
    Self-diagnostic utility to verify q2-bugbase installation and environment readiness.
    """
    print("===============================================================")
    print("  q2-bugbase Self-Diagnostic & Dependency Verification")
    print("===============================================================")
    print("✓ Python version:", sys.version.split()[0])
    
    try:
        bugbase_db, rank_lookups = _load_official_bugbase_db()
        n_otus = len(bugbase_db)
        n_traits = len([c for c in bugbase_db.columns if c != '16S_Copy_Number'])
        print(f"✓ Official BugBase DB loaded successfully! ({n_otus:,} reference OTUs, {n_traits} phenotypes)")
        print(f"✓ Hash lookup tables indexed for ranks: {', '.join(rank_lookups.keys())}")
    except Exception as e:
        print(f"❌ Failed to load BugBase database: {e}")
        return False

    print("===============================================================")
    print("[ SUCCESS ] q2-bugbase environment is 100% ready for production!")
    print("===============================================================")
    return True

if __name__ == "__main__":
    success = check_environment()
    sys.exit(0 if success else 1)

