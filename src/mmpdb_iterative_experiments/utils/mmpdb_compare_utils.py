"""
Utility functions for comparing MMPA and CSVD files.
"""

import difflib
import pathlib
import shutil
import subprocess
import sys
import math
import sqlite3
import pandas as pd
from typing import List, Optional, TextIO
from pandas.testing import assert_frame_equal

SQLITE_HEADER_MAGIC = b"SQLite format 3\x00"


def has_sqlite_header(header_bytes: bytes) -> bool:
    """Check whether a byte buffer starts with the SQLite file format magic header.

    Args:
        header_bytes: First bytes read from a candidate database file

    Returns:
        True if the buffer starts with the SQLite format 3 magic string
    """
    return header_bytes.startswith(SQLITE_HEADER_MAGIC)


# Tables expected in an mmpdb index database schema
MMPDB_INDEX_REQUIRED_TABLES = frozenset(
    {
        "constant_smiles",
        "compound",
        "dataset",
        "environment_fingerprint",
        "pair",
        "compound_property",
        "property_name",
        "rule",
        "rule_environment",
        "rule_environment_statistics",
        "rule_smiles",
    }
)


def validate_mmpdb_index_database(db_path: pathlib.Path) -> None:
    """Validate that a path is a readable SQLite database with the mmpdb index
    schema.

    Only the file header and schema (sqlite_master) are inspected, so this
    is fast even for multi-gigabyte database files - no data tables are
    scanned.

    Args:
        db_path: Path to check

    Raises:
        ValueError: If the file is not a valid SQLite database, cannot be
            opened, or is missing any of the required mmpdb index tables
    """
    with open(db_path, "rb") as f:
        header = f.read(len(SQLITE_HEADER_MAGIC))
    if not has_sqlite_header(header):
        raise ValueError(f"Not a SQLite database (bad file header): {db_path}")

    try:
        conn = sqlite3.connect(db_path)
        try:
            existing_tables = {
                row[0]
                for row in conn.execute(
                    "SELECT name FROM sqlite_master WHERE type='table'"
                )
            }
        finally:
            conn.close()
    except sqlite3.Error as e:
        raise ValueError(f"Could not open SQLite database {db_path}: {e}") from e

    missing = MMPDB_INDEX_REQUIRED_TABLES - existing_tables
    if missing:
        raise ValueError(
            f"mmpdb index database missing required table(s) {sorted(missing)}: {db_path}"
        )


def round_floats_in_line(line: str, decimal_places: int = 3) -> str:
    """Round all floating-point numbers in a tab-separated line to the specified decimal places."""
    def try_round(value: str) -> str:
        try:
            rounded_value = math.floor(float(value) * 10**decimal_places) / 10**decimal_places
            return str(rounded_value)
        except ValueError:
            return value

    return "\t".join(try_round(entry) for entry in line.split("\t"))

def compare_files(file1: pathlib.Path, file2: pathlib.Path, compare_results_file: TextIO) -> bool:
    """Compare two files line by line and return True if differences are found."""
    with open(file1, "r", encoding="utf-8") as f1, open(file2, "r", encoding="utf-8") as f2:
        lines1 = [round_floats_in_line(line.rstrip()) for line in f1]
        lines2 = [round_floats_in_line(line.rstrip()) for line in f2]

    # Check if files are identical
    if lines1 != lines2:
        diff = list(difflib.unified_diff(
            lines1, lines2,
            fromfile=str(file1), tofile=str(file2),
            lineterm=""
        ))
        compare_results_file.write("Differences found:\n")
        compare_results_file.write("\n".join(diff))
        compare_results_file.write("\n\n")
        compare_results_file.flush()
        return True

    return False

def normalize_date_and_title_fields(lines: List[str]) -> List[str]:
    """Normalize date and title fields in dataset.csv for comparison."""
    result = []
    for line in lines:
        parts = line.split("\t")
        if len(parts) > 3:
            parts[3] = "DATE_IGNORED"
        if len(parts) > 2:
            parts[2] = "TITLE_IGNORED"
        result.append("\t".join(parts))
    return result

def validate_prerequisites(tool_paths: list[pathlib.Path], input_paths: list[pathlib.Path]) -> None:
    """Validate that all required tools and input files exist."""
    missing_files = []

    for path in tool_paths + input_paths:
        if not path.exists():
            missing_files.append(str(path))

    if missing_files:
        print("Error: Missing required files/tools:")
        for file in missing_files:
            print(f"  - {file}")
        sys.exit(1)

def get_version_info(tool_paths: list[pathlib.Path]) -> dict[str, str]:
    """Get version information for the specified tools."""
    versions = {}

    for tool_path in tool_paths:
        result = subprocess.run([str(tool_path), "--version"], 
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if result.returncode == 0:
            versions[tool_path.name] = result.stdout.split(",")[-1].strip()
        else:
            versions[tool_path.name] = "unknown"

    return versions

def create_databases(
    output_folder: pathlib.Path,
    mmpdb_path: pathlib.Path,
    mmpdb_v3_path: pathlib.Path,
    smi_file_path: pathlib.Path,
    properties_file_path: pathlib.Path,
    db_a_filename: str,
    db_b_filename: str,
    fragdb_filename: str
) -> None:
    """Create the fragment database and both mmpdb databases."""
    db_a_path = output_folder / db_a_filename
    db_b_path = output_folder / db_b_filename
    fragdb_path = output_folder / fragdb_filename

    print("Creating databases...")

    # Create fragment database
    if not fragdb_path.exists():
        print("Creating fragment database...")
        result = subprocess.run([
            str(mmpdb_path), "fragment", str(smi_file_path),
            "-o", str(fragdb_path), "--delimiter", "tab"
        ])
        if result.returncode != 0:
            print("Error: Failed to create fragment database")
            sys.exit(1)
        print("Fragment database created successfully.")
    else:
        print("Fragment database already exists, skipping creation.")

    # Create database A (original mmpdb)
    if not db_a_path.exists():
        print("Creating database A with new mmpdb...")
        result = subprocess.run([
            str(mmpdb_path), "index", str(fragdb_path),
            "-o", str(db_a_path), "--properties", str(properties_file_path)
        ])
        if result.returncode != 0:
            print("Error: Failed to create database A")
            sys.exit(1)
        print("Database A created successfully.")
    else:
        print("Database A already exists, skipping creation.")

    # Create database B
    if not db_b_path.exists():
        print("Creating database B with original (v3) mmpdb...")
        result = subprocess.run([
            str(mmpdb_v3_path), "index", str(fragdb_path),
            "-o", str(db_b_path), "--properties", str(properties_file_path)
        ])
        if result.returncode != 0:
            print("Error: Failed to create database B")
            sys.exit(1)
        print("Database B created successfully.")
    else:
        print("Database B already exists, skipping creation.")

def setup_output_folder(output_folder: pathlib.Path, properties_file_path: pathlib.Path) -> None:
    """Create and prepare the output folder."""
    if output_folder.exists() and output_folder.is_dir():
        print(f"Output folder '{output_folder}' already exists. Clearing contents...")
        for item in output_folder.iterdir():
            if item.is_dir():
                shutil.rmtree(item)
            else:
                item.unlink()
        print("Folder contents cleared.")
    else:
        print(f"Creating output folder '{output_folder}'...")
        output_folder.mkdir(parents=True, exist_ok=True)
        print("Folder created.")

    # Copy properties file
    properties_path = output_folder / properties_file_path.name

    if properties_file_path.exists():
        print("Copying properties file to output folder...")
        shutil.copy2(properties_file_path, properties_path)
        print("Properties file copied successfully.")
    else:
        print(f"Warning: Properties file '{properties_file_path}' not found.")


def write_stats_comparison(db_a_path: pathlib.Path, db_b_path: pathlib.Path, compare_results_file: TextIO) -> None:
    """Compare statistics between database A and database B and write results to file.
    
    Args:
        db_a_path: Path to database A
        db_b_path: Path to database B
        compare_results_file: File handle to write comparison results
    """
    def get_rule_env_df(con):
        query = """
        SELECT
            rs.smiles as from_smiles,
            rs2.smiles as to_smiles,
            ref.smarts,
            re.radius,
            re.num_pairs
        FROM rule_environment re
        JOIN rule r ON re.rule_id = r.id
        JOIN rule_smiles rs ON r.from_smiles_id = rs.id
        JOIN rule_smiles rs2 ON r.to_smiles_id = rs2.id
        JOIN environment_fingerprint ref ON re.environment_fingerprint_id = ref.id
        """
        return pd.read_sql_query(query, con)

    def get_rule_stats_df(con):
        query = """
        SELECT
            rs.smiles as from_smiles,
            rs2.smiles as to_smiles,
            ref.smarts,
            re.radius,
            re.num_pairs,
            res.count,
            res.p_value,
            res.paired_t,
            res.max,
            res.q3,
            res.median,
            res.q1,
            res.min,
            res.skewness,
            res.kurtosis,
            res.std,
            res.avg
        FROM rule_environment re
        JOIN rule_environment_statistics res ON re.id = res.rule_environment_id
        JOIN rule r ON re.rule_id = r.id
        JOIN rule_smiles rs ON r.from_smiles_id = rs.id
        JOIN rule_smiles rs2 ON r.to_smiles_id = rs2.id
        JOIN environment_fingerprint ref ON re.environment_fingerprint_id = ref.id
        """
        return pd.read_sql_query(query, con)

    def get_compound_df(con):
        query = """
            SELECT
                public_id,
                input_smiles,
                clean_smiles,
                clean_num_heavies 
            FROM
                compound
        """
        return pd.read_sql_query(query, con)

    db_a_con = sqlite3.connect(db_a_path)
    db_b_con = sqlite3.connect(db_b_path)

    # Compare pair counts
    compare_results_file.write("Comparing pair counts:\n")
    db_a_con.row_factory = sqlite3.Row
    db_b_con.row_factory = sqlite3.Row

    db_a_pair_count = db_a_con.execute("SELECT COUNT(*) as count FROM pair").fetchone()
    db_b_pair_count = db_b_con.execute("SELECT COUNT(*) as count FROM pair").fetchone()

    compare_results_file.write(f"Database A pair count: {db_a_pair_count['count']}\n")
    compare_results_file.write(f"Database B pair count: {db_b_pair_count['count']}\n")

    if db_a_pair_count['count'] == db_b_pair_count['count']:
        compare_results_file.write("Pair counts are identical across databases.\n")
    else:
        compare_results_file.write(f"Difference in pair counts: {db_b_pair_count['count']} - {db_a_pair_count['count']} = {db_b_pair_count['count'] - db_a_pair_count['count']}\n")

    # Reset row factory for pandas queries
    db_a_con.row_factory = None
    db_b_con.row_factory = None

    # Compare rule environments
    db_b_df = get_rule_env_df(db_b_con)
    db_a_df = get_rule_env_df(db_a_con)

    compare_cols = ["from_smiles", "to_smiles", "smarts", "radius", "num_pairs"]
    db_b_df_sorted = db_b_df.sort_values(compare_cols).reset_index(drop=True)
    db_a_df_sorted = db_a_df.sort_values(compare_cols).reset_index(drop=True)

    compare_results_file.write("\nComparing rule environments:\n")
    compare_results_file.write(f"Database B has {len(db_b_df)} rule environments\n")
    compare_results_file.write(f"Database A has {len(db_a_df)} rule environments\n")

    if len(db_b_df_sorted) == len(db_a_df_sorted):
        try:
            assert_frame_equal(db_a_df_sorted, db_b_df_sorted, check_exact=False, atol=1e-2)
            compare_results_file.write("Rule environments are identical across databases.\n")
        except AssertionError as e:
            compare_results_file.write("Differences found in rule environments:\n")
            compare_results_file.write(str(e) + "\n")
    else:
        compare_results_file.write(f"Difference in number of rule environments: {len(db_b_df_sorted)} - {len(db_a_df_sorted)} = {len(db_b_df_sorted) - len(db_a_df_sorted)}\n")

    # Compare rule statistics
    db_b_stats_df = get_rule_stats_df(db_b_con)
    db_a_stats_df = get_rule_stats_df(db_a_con)

    db_b_stats_df_sorted = db_b_stats_df.sort_values(db_b_stats_df.columns.tolist()).reset_index(drop=True)
    db_a_stats_df_sorted = db_a_stats_df.sort_values(db_a_stats_df.columns.tolist()).reset_index(drop=True)

    compare_results_file.write("\nComparing rule statistics:\n")
    compare_results_file.write(f"Database B has {len(db_b_stats_df)} rule statistics\n")
    compare_results_file.write(f"Database A has {len(db_a_stats_df)} rule statistics\n")

    if len(db_b_stats_df_sorted) == len(db_a_stats_df_sorted):
        try:
            assert_frame_equal(db_a_stats_df_sorted, db_b_stats_df_sorted, check_exact=False, atol=1e-2)
            compare_results_file.write("Rule statistics are identical across databases.\n")
        except AssertionError as e:
            compare_results_file.write("Differences found in rule statistics:\n")
            compare_results_file.write(str(e) + "\n")
    else:
        compare_results_file.write(f"Different number of rule statistics: db_b={len(db_b_stats_df_sorted)}, db_a={len(db_a_stats_df_sorted)}\n")
        compare_results_file.write(f"Difference in number of rule statistics: {len(db_b_stats_df_sorted)} - {len(db_a_stats_df_sorted)} = {len(db_b_stats_df_sorted) - len(db_a_stats_df_sorted)}\n")

    # Compare compounds
    db_b_compound_df = get_compound_df(db_b_con)
    db_a_compound_df = get_compound_df(db_a_con)

    db_b_compound_df_sorted = db_b_compound_df.sort_values(db_b_compound_df.columns.tolist()).reset_index(drop=True)
    db_a_compound_df_sorted = db_a_compound_df.sort_values(db_a_compound_df.columns.tolist()).reset_index(drop=True)

    compare_results_file.write("\nComparing compounds:\n")
    compare_results_file.write(f"Database B has {len(db_b_compound_df)} compounds\n")
    compare_results_file.write(f"Database A has {len(db_a_compound_df)} compounds\n")

    if len(db_b_compound_df_sorted) == len(db_a_compound_df_sorted):
        try:
            assert_frame_equal(db_a_compound_df_sorted, db_b_compound_df_sorted, check_exact=False, atol=1e-2)
            compare_results_file.write("Compounds are identical across databases.\n")
        except AssertionError as e:
            compare_results_file.write("Differences found in compounds:\n")
            compare_results_file.write(str(e) + "\n")
    else:
        compare_results_file.write(f"Different number of compounds: db_b={len(db_b_compound_df_sorted)}, db_a={len(db_a_compound_df_sorted)}\n")
        compare_results_file.write(f"Difference in number of compounds: {len(db_b_compound_df_sorted)} - {len(db_a_compound_df_sorted)} = {len(db_b_compound_df_sorted) - len(db_a_compound_df_sorted)}\n")

    # Compare compounds without pairs (uses module-level function)
    compare_results_file.write("\nComparing compounds without pairs:\n")

    db_a_con.row_factory = None
    db_b_con.row_factory = None

    no_pairs_in_a = get_compounds_without_pairs(db_a_con)
    no_pairs_in_b = get_compounds_without_pairs(db_b_con)

    compare_results_file.write(
        f"Database A has {len(no_pairs_in_a)} compounds without pairs\n"
    )
    compare_results_file.write(
        f"Database B has {len(no_pairs_in_b)} compounds without pairs\n"
    )

    # Find overlapping and unique unpaired compounds
    common_no_pairs = no_pairs_in_a & no_pairs_in_b
    only_no_pairs_in_a = no_pairs_in_a - no_pairs_in_b
    only_no_pairs_in_b = no_pairs_in_b - no_pairs_in_a

    if common_no_pairs:
        compare_results_file.write(
            f"Compounds without pairs in both databases: {len(common_no_pairs)}\n"
        )

    if only_no_pairs_in_a or only_no_pairs_in_b:
        compare_results_file.write("Different compounds without pairs:\n")
        if only_no_pairs_in_a:
            compare_results_file.write(
                f"  Only in A (no pairs): {len(only_no_pairs_in_a)}\n"
            )
        if only_no_pairs_in_b:
            compare_results_file.write(
                f"  Only in B (no pairs): {len(only_no_pairs_in_b)}\n"
            )

    db_a_con.close()
    db_b_con.close()


def compare_datasets(db_a_con, db_b_con, compare_results_file):
    """Compare the datasets table between database A and database B and log results."""
    def get_dataset_df(con):
        query = """
        SELECT * FROM dataset
        """
        return pd.read_sql_query(query, con)

    db_a_dataset_df = get_dataset_df(db_a_con)
    db_b_dataset_df = get_dataset_df(db_b_con)

    compare_results_file.write("\nComparing datasets table:\n")

    try:
        assert_frame_equal(db_a_dataset_df, db_b_dataset_df, check_exact=False, atol=1e-3)
        compare_results_file.write("Datasets table is almost identical across databases (within tolerance).\n")
    except AssertionError as e:
        compare_results_file.write("Differences found in datasets table:\n")
        compare_results_file.write(str(e) + "\n")


def get_compound_differences(
    db_a_path: pathlib.Path, db_b_path: pathlib.Path
) -> tuple[set[str], set[str]]:
    """Identify compounds that differ between two MMPDB databases.

    Compounds are identified by their ``public_id`` (e.g. ``CHEMBL1234``),
    which is the stable entity identifier within an MMPDB index. 

    Args:
        db_a_path: Path to database A
        db_b_path: Path to database B

    Returns:
        A tuple of (compounds_only_in_a, compounds_only_in_b) containing the
        public_id of compounds that are different between the two databases.
    """
    def get_compound_df(con):
        query = """
            SELECT
                public_id,
                input_smiles,
                clean_smiles,
                clean_num_heavies 
            FROM
                compound
        """
        return pd.read_sql_query(query, con)

    db_a_con = sqlite3.connect(db_a_path)
    db_b_con = sqlite3.connect(db_b_path)

    db_a_compound_df = get_compound_df(db_a_con)
    db_b_compound_df = get_compound_df(db_b_con)

    db_a_con.close()
    db_b_con.close()

    # Find the differing compounds by public_id (the entity identifier)
    set_a = set(db_a_compound_df['public_id'])
    set_b = set(db_b_compound_df['public_id'])
    compounds_only_in_a = set_a - set_b
    compounds_only_in_b = set_b - set_a

    return compounds_only_in_a, compounds_only_in_b


def get_constant_pair_count_differences(
    db_a_path: pathlib.Path, db_b_path: pathlib.Path
) -> pd.DataFrame:
    """Find constants whose per-constant pair count differs between two MMPDB
    index databases.

    Both databases are attached to a single in-memory SQLite connection and
    the aggregation, join, and diff filtering are all performed in SQL,
    so only the (typically tiny) set of actually differing constants is
    transferred back to Python - the two per-constant count tables (one
    row per constant, on the order of millions of rows each) never leave
    SQLite.

    Args:
        db_a_path: Path to database A
        db_b_path: Path to database B

    Returns:
        DataFrame with columns [constant_smiles, pairs_a, pairs_b] for every
        constant where the pair count differs between the two databases
        (0 if the constant is entirely absent from one of them).
        constant_smiles retains mmpdb's labeled '[*:n]' notation.
    """
    con = sqlite3.connect(":memory:")
    try:
        con.execute("ATTACH DATABASE ? AS db_a", (str(db_a_path),))
        con.execute("ATTACH DATABASE ? AS db_b", (str(db_b_path),))
        con.execute("PRAGMA db_a.cache_size = -1000000")
        con.execute("PRAGMA db_b.cache_size = -1000000")
        con.execute("PRAGMA temp_store = MEMORY")

        con.execute("""
            CREATE TEMP TABLE counts_a AS
            SELECT cs.smiles AS constant_smiles, COUNT(*) AS n
              FROM db_a.pair p JOIN db_a.constant_smiles cs ON p.constant_id = cs.id
             GROUP BY p.constant_id
        """)
        con.execute("""
            CREATE TEMP TABLE counts_b AS
            SELECT cs.smiles AS constant_smiles, COUNT(*) AS n
              FROM db_b.pair p JOIN db_b.constant_smiles cs ON p.constant_id = cs.id
             GROUP BY p.constant_id
        """)
        con.execute("CREATE UNIQUE INDEX idx_counts_a ON counts_a(constant_smiles)")
        con.execute("CREATE UNIQUE INDEX idx_counts_b ON counts_b(constant_smiles)")

        diff_df = pd.read_sql_query(
            """
            SELECT
                COALESCE(a.constant_smiles, b.constant_smiles) AS constant_smiles,
                COALESCE(a.n, 0) AS pairs_a,
                COALESCE(b.n, 0) AS pairs_b
              FROM counts_a a
              FULL OUTER JOIN counts_b b ON a.constant_smiles = b.constant_smiles
             WHERE COALESCE(a.n, 0) != COALESCE(b.n, 0)
        """,
            con,
        )
    finally:
        con.close()

    return diff_df


def get_total_pair_count(db_path: pathlib.Path) -> int:
    """Get the total row count of the pair table for an MMPDB index database.

    Args:
        db_path: Path to the mmpdb index database

    Returns:
        Total number of rows in the pair table
    """
    with sqlite3.connect(db_path) as con:
        return con.execute("SELECT COUNT(*) FROM pair").fetchone()[0]


def validate_ruleenv_numpairs_to_tablecount_consistency(
    db_path: pathlib.Path,
) -> tuple[bool, int, int]:
    """Cross-check the stored rule_environment.num_pairs against the actual pair
    table row count, and report whether they agree.

    The per-object pair-count analysis trusts rule_environment.num_pairs instead
    of scanning the ~10^8-row pair table. This function justifies that trust:
    every pair belongs to exactly one rule environment, so the sum of num_pairs
    over all rule environments must equal the pair table row count. The equality
    check is performed here so callers only have to report the verdict.

    Args:
        db_path: Path to the mmpdb index database

    Returns:
        Tuple (is_consistent, sum_num_pairs, pair_row_count), where is_consistent
        is True iff sum_num_pairs == pair_row_count (the supporting counts are
        returned alongside so callers can report them).
    """

    with sqlite3.connect(db_path) as con:
        sum_num_pairs = con.execute(
            "SELECT COALESCE(SUM(num_pairs), 0) FROM rule_environment"
        ).fetchone()[0]
        pair_row_count = con.execute("SELECT COUNT(*) FROM pair").fetchone()[0]
    return sum_num_pairs == pair_row_count, sum_num_pairs, pair_row_count


def load_table_rows_to_pair_counts(db_path: pathlib.Path) -> tuple[dict, dict, dict]:
    """Load per-row pair counts for the rule_environment, rule and rule_smiles
    tables in a single pass over the rule_environment table.

    Uses the stored rule_environment.num_pairs as each environment's pair count
    (validated by validate_num_pairs_consistency), so the large pair table is
    never scanned. The rule_smiles and environment_fingerprint id->smiles maps are
    built once and their string objects are reused in every key, keeping the dicts
    compact (the same interning trick as the key-based comparison).

    Pair-count semantics:
      - rule_environment: num_pairs of that environment (keys are unique, so this
        is a direct assignment).
      - rule: sum of num_pairs over the rule's environments.
      - rule_smiles: sum of num_pairs over every environment whose rule references
        the fragment as its from- OR to-side. Every pair's rule has a distinct
        from- and to-fragment, so each pair contributes to exactly two rule_smiles
        buckets and the rule_smiles totals sum to twice the pair count.

    Args:
        db_path: Path to the mmpdb index database

    Returns:
        Tuple of three dicts:
          - re_counts:          {(from_smiles, to_smiles, smarts, radius): pairs}
          - rule_counts:        {(from_smiles, to_smiles): pairs}
          - rule_smiles_counts: {smiles: pairs}
    """
    con = sqlite3.connect(db_path)
    try:
        rule_smiles_by_id = dict(con.execute("SELECT id, smiles FROM rule_smiles"))
        smarts_by_id = dict(
            con.execute("SELECT id, smarts FROM environment_fingerprint")
        )

        re_counts: dict = {}
        rule_counts: dict = {}
        rule_smiles_counts: dict = {}

        cursor = con.execute(
            """
            SELECT r.from_smiles_id, r.to_smiles_id,
                   re.environment_fingerprint_id, re.radius, re.num_pairs
            FROM rule_environment re
            JOIN rule r ON re.rule_id = r.id
            """
        )
        for from_id, to_id, ef_id, radius, num_pairs in cursor:
            from_smiles = rule_smiles_by_id[from_id]
            to_smiles = rule_smiles_by_id[to_id]

            re_counts[(from_smiles, to_smiles, smarts_by_id[ef_id], radius)] = num_pairs

            rule_key = (from_smiles, to_smiles)
            rule_counts[rule_key] = rule_counts.get(rule_key, 0) + num_pairs

            rule_smiles_counts[from_smiles] = (
                rule_smiles_counts.get(from_smiles, 0) + num_pairs
            )
            rule_smiles_counts[to_smiles] = (
                rule_smiles_counts.get(to_smiles, 0) + num_pairs
            )

        return re_counts, rule_counts, rule_smiles_counts
    finally:
        con.close()


def diff_pair_counts(counts_a: dict, counts_b: dict) -> list:
    """Return the rows whose pair count differs between two {key: pairs} dicts.

    Pure operator over the two mappings; the Python analogue of
    get_constant_pair_count_differences (the per-row counts are produced by
    load_table_pair_counts rather than in SQL).

    Args:
        counts_a: {row_key: pairs} for database A (extended)
        counts_b: {row_key: pairs} for database B (full/reference)

    Returns:
        List of (row_key, pairs_a, pairs_b) tuples for every key whose count
        differs (0 if the key is absent from one side).
    """

    differing = []
    for key in counts_a.keys() | counts_b.keys():
        pairs_a = counts_a.get(key, 0)
        pairs_b = counts_b.get(key, 0)
        if pairs_a != pairs_b:
            differing.append((key, pairs_a, pairs_b))
    return differing


def get_constant_pairs_with_table_keys(
    db_path: pathlib.Path, differing_constants: set
) -> pd.DataFrame:
    """Return one row per pair belonging to one of differing_constants, carrying
    the rule_environment/rule/rule_smiles keys the pair contributes to.

    Every constant that is not cap-affected has identical pairs in both builds, so
    only pairs whose constant is one of the (few) differing constants can
    contribute to a per-row count difference. Restricting to those constants
    keeps this query cheap. The caller aggregates the rows into per-(row,
    constant) cells at each table to attribute row differences to constants;
    any row difference NOT covered here (e.g. a zero-net constant that merely
    redistributed its pairs) surfaces as a residual against load_table_pair_counts.

    Args:
        db_path: Path to the mmpdb index database
        differing_constants: Labeled constant SMILES known to differ between the
            two databases (constant_smiles values, '[*:n]' notation)

    Returns:
        DataFrame with columns [from_smiles, to_smiles, smarts, radius,
        constant_smiles], one row per matching pair.
    """

    con = sqlite3.connect(db_path)
    try:
        con.execute("CREATE TEMP TABLE diff_consts (smiles TEXT PRIMARY KEY)")
        con.executemany(
            "INSERT INTO diff_consts VALUES (?)",
            [(s,) for s in differing_constants],
        )
        return pd.read_sql_query(
            """
            SELECT rs1.smiles AS from_smiles,
                   rs2.smiles AS to_smiles,
                   ef.smarts  AS smarts,
                   re.radius  AS radius,
                   cs.smiles  AS constant_smiles
            FROM pair p
            JOIN constant_smiles cs ON p.constant_id = cs.id
            JOIN diff_consts dc ON cs.smiles = dc.smiles
            JOIN rule_environment re ON p.rule_environment_id = re.id
            JOIN rule r ON re.rule_id = r.id
            JOIN rule_smiles rs1 ON r.from_smiles_id = rs1.id
            JOIN rule_smiles rs2 ON r.to_smiles_id = rs2.id
            JOIN environment_fingerprint ef ON re.environment_fingerprint_id = ef.id
            """,
            con,
        )
    finally:
        con.close()


def get_compounds_without_pairs(con) -> set[str]:
    """Get public_id of all compounds that don't participate in any pair.

    Uses set difference - efficient approach with linear scans:
    1. Get all compound IDs from compound table (O(n))
    2. Get all unique compound IDs referenced in pairs from both columns (2 × O(m))
    3. Set difference to find unpaired compounds

    Args:
        con: SQLite database connection

    Returns:
        Set of public_id strings for compounds without any pairs
    """
    all_compounds = {
        row[0]: row[1] for row in con.execute("SELECT id, public_id FROM compound")
    }

    paired_ids = set()
    paired_ids.update(
        row[0] for row in con.execute("SELECT DISTINCT compound1_id FROM pair")
    )
    paired_ids.update(
        row[0] for row in con.execute("SELECT DISTINCT compound2_id FROM pair")
    )

    unpaired_compound_ids = set(all_compounds.keys()) - paired_ids

    return {all_compounds[id_] for id_ in unpaired_compound_ids}


def get_compound_differences_and_write(
    db_a_path: pathlib.Path,
    db_b_path: pathlib.Path,
    output_file: pathlib.Path,
    label_a: str = "A",
    label_b: str = "B",
) -> None:
    """Identify compound differences between databases and write SMILES to file.

    Compounds are identified by ``public_id``. 

    Args:
        db_a_path: Path to database A
        db_b_path: Path to database B
        output_file: Path to the output .smi file
        label_a: Label for database A (default: "A")
        label_b: Label for database B (default: "B")
    """
    compounds_only_in_a, compounds_only_in_b = get_compound_differences(
        db_a_path, db_b_path
    )

    # Also get compounds without pairs in each database
    db_a_con = sqlite3.connect(db_a_path)
    db_b_con = sqlite3.connect(db_b_path)

    no_pairs_in_a = get_compounds_without_pairs(db_a_con)
    no_pairs_in_b = get_compounds_without_pairs(db_b_con)

    # Get common compounds (in both databases) that are unpaired
    all_compounds_a = set(
        row[0] for row in db_a_con.execute("SELECT public_id FROM compound")
    )
    all_compounds_b = set(
        row[0] for row in db_b_con.execute("SELECT public_id FROM compound")
    )

    common_compounds = all_compounds_a & all_compounds_b
    no_pairs_in_common_a = (
        no_pairs_in_a & common_compounds
    )  # Unpaired in A, but present in both
    no_pairs_in_common_b = (
        no_pairs_in_b & common_compounds
    )  # Unpaired in B, but present in both

    # Build public_id -> clean_smiles maps for output
    id_to_smiles_a = dict(
        db_a_con.execute("SELECT public_id, clean_smiles FROM compound")
    )
    id_to_smiles_b = dict(
        db_b_con.execute("SELECT public_id, clean_smiles FROM compound")
    )

    db_a_con.close()
    db_b_con.close()

    # Merge both maps so every public_id can be resolved to a SMILES
    merged_smiles = {**id_to_smiles_a, **id_to_smiles_b}

    def _to_tuples(
        ids: set[str],
    ) -> set[tuple[str, str]]:
        """Convert a set of public_ids to (public_id, clean_smiles) tuples."""
        return {(pid, merged_smiles.get(pid, "")) for pid in ids}

    if (
        compounds_only_in_a
        or compounds_only_in_b
        or no_pairs_in_common_a
        or no_pairs_in_common_b
    ):
        write_smiles_differences(
            compounds_only_in_a=_to_tuples(compounds_only_in_a),
            compounds_only_in_b=_to_tuples(compounds_only_in_b),
            output_file=output_file,
            label_a=label_a,
            label_b=label_b,
            no_pairs_in_a=_to_tuples(no_pairs_in_common_a),
            no_pairs_in_b=_to_tuples(no_pairs_in_common_b),
        )


def write_smiles_differences(
    compounds_only_in_a: set[tuple[str, str]],
    compounds_only_in_b: set[tuple[str, str]],
    output_file: pathlib.Path,
    label_a: str = "A",
    label_b: str = "B",
    no_pairs_in_a: Optional[set[tuple[str, str]]] = None,
    no_pairs_in_b: Optional[set[tuple[str, str]]] = None,
) -> None:
    """Write public_id and SMILES of different compounds to a file.

    Each entry is a (public_id, clean_smiles) tuple. The output format is
    ``public_id\\tSMILES\\tLabel``.

    Args:
        compounds_only_in_a: Set of (public_id, clean_smiles) unique to database A
        compounds_only_in_b: Set of (public_id, clean_smiles) unique to database B
        output_file: Path to the output .smi file
        label_a: Label for database A (default: "A")
        label_b: Label for database B (default: "B")
        no_pairs_in_a: Set of (public_id, clean_smiles) in common but without pairs
            in database A (optional)
        no_pairs_in_b: Set of (public_id, clean_smiles) in common but without pairs
            in database B (optional)
    """
    # Default empty sets if not provided
    if no_pairs_in_a is None:
        no_pairs_in_a = set()
    if no_pairs_in_b is None:
        no_pairs_in_b = set()

    with open(output_file, "w", encoding="utf-8") as smiles_file:
        smiles_file.write("# Format: public_id\tSMILES\tLabel\n")

        # Write compounds unique to each database
        if compounds_only_in_a:
            for pid, smiles in sorted(compounds_only_in_a):
                smiles_file.write(f"{pid}\t{smiles}\tonly_in_{label_a}\n")

        if compounds_only_in_b:
            for pid, smiles in sorted(compounds_only_in_b):
                smiles_file.write(f"{pid}\t{smiles}\tonly_in_{label_b}\n")

        # Write compounds without pairs (but present in both databases)
        if no_pairs_in_a:
            for pid, smiles in sorted(no_pairs_in_a):
                smiles_file.write(f"{pid}\t{smiles}\tno_pair_in_{label_a}\n")

        if no_pairs_in_b:
            for pid, smiles in sorted(no_pairs_in_b):
                smiles_file.write(f"{pid}\t{smiles}\tno_pair_in_{label_b}\n")
