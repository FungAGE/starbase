"""Starbase accession tags: parsing, formatting and minting.

Two kinds of accession:
- SSA: group accession (table accessions). One SSA can cover several ships.
- SSB: ship accession (table ship_accessions), one per ship.

A tag is the prefix plus a zero-padded number, optionally followed by
".<version>" for display: SSB005202, SSB005202.2. The canonical width is 6
digits. Older data still has 7-digit SSBs (SSB0005202); they parse to the
same number.

New numbers come only from mint_accession(), which takes them from the
accession_counters table under a row lock, so two writers can never mint the
same number and a retired number is never reused. Do not compute "max + 1"
anywhere else.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import datetime
from typing import Iterable, Optional

from sqlalchemy import text

from src.config.logging import get_logger

logger = get_logger(__name__)

PREFIXES = ("SSA", "SSB")
NUMBER_WIDTH = 6

_ACCESSION_RE = re.compile(r"^\s*(SS[AB])0*(\d+)(?:\.(\d+))?\s*$", re.IGNORECASE)


@dataclass(frozen=True)
class Accession:
    prefix: str  # "SSA" or "SSB"
    number: int
    version: Optional[int] = None

    @property
    def tag(self) -> str:
        """Canonical tag without version, e.g. SSB005202."""
        return format_accession(self.prefix, self.number)

    @property
    def display(self) -> str:
        """Tag with version when there is one, e.g. SSB005202.2."""
        if self.version is None:
            return self.tag
        return f"{self.tag}.{self.version}"


def parse_accession(value) -> Optional[Accession]:
    """Parse "SSB005202", "SSB0005202.2", " ssa12 " and the like; None if not an accession."""
    if value is None:
        return None
    match = _ACCESSION_RE.match(str(value))
    if not match:
        return None
    prefix, number, version = match.groups()
    return Accession(
        prefix=prefix.upper(),
        number=int(number),
        version=int(version) if version is not None else None,
    )


def format_accession(prefix: str, number: int) -> str:
    """Canonical tag for prefix and number: format_accession("SSB", 42) == "SSB000042"."""
    prefix = prefix.upper()
    if prefix not in PREFIXES:
        raise ValueError(f"Invalid accession prefix: {prefix!r}")
    if number < 1:
        raise ValueError(f"Invalid accession number: {number!r}")
    return f"{prefix}{number:0{NUMBER_WIDTH}d}"


def strip_version(value) -> Optional[str]:
    """Tag without its ".<version>" suffix, padding left as stored.

    Use it before storing or looking up a tag that may come from a display
    value. Padding is kept, so "SSB0005202.1" gives "SSB0005202" and still
    matches the stored 7-digit tag. Anything that is not an accession is
    returned stripped of whitespace (None stays None).
    """
    if value is None:
        return None
    value = str(value).strip()
    if parse_accession(value) is None:
        return value
    return value.split(".", 1)[0]


def max_accession_number(tags: Iterable, prefix: str) -> int:
    """Largest number among tags that parse with prefix (0 if none)."""
    prefix = prefix.upper()
    numbers = [
        acc.number
        for acc in (parse_accession(tag) for tag in tags)
        if acc is not None and acc.prefix == prefix
    ]
    return max(numbers, default=0)


# Tables and columns that hold accession tags. Every number in them counts as
# used, so the counter never hands it out again. Missing tables are skipped.
_TAG_SOURCES = {
    "SSA": [
        ("accessions", "accession_tag"),
        ("accessions_archive", "accession_tag"),
        ("accessions_archive", "new_accession_tag"),
        ("submissions", "accession_tag"),
        ("accession_reservations", "tag"),
    ],
    "SSB": [
        ("ship_accessions", "ship_accession_tag"),
        ("submissions", "ship_accession_tag"),
        ("accession_reservations", "tag"),
    ],
}


def used_accession_floor(connection, prefix: str) -> int:
    """Largest accession number already used anywhere in the database for prefix."""
    from sqlalchemy import inspect

    prefix = prefix.upper()
    tables = set(inspect(connection).get_table_names())
    floor = 0
    for table, column in _TAG_SOURCES[prefix]:
        if table not in tables:
            continue
        rows = connection.execute(
            text(f'SELECT "{column}" FROM {table} WHERE "{column}" LIKE :p'),
            {"p": f"{prefix}%"},
        )
        floor = max(floor, max_accession_number((r[0] for r in rows), prefix))
    return floor


def mint_accession(session, prefix: str) -> str:
    """Take the next free accession number for prefix, inside the session's transaction.

    The no-op UPDATE comes first on purpose: it takes the write lock (SQLite)
    or the row lock (Postgres) on the counter before anything is read, so a
    concurrent minter waits instead of reading the same value. The number is
    final once the session commits; if it rolls back, the number is free again.
    """
    prefix = prefix.upper()
    if prefix not in PREFIXES:
        raise ValueError(f"Invalid accession prefix: {prefix!r}")

    lock = text(
        "UPDATE accession_counters SET last_value = last_value WHERE prefix = :prefix"
    )
    if not session.execute(lock, {"prefix": prefix}).rowcount:
        # Fresh database: create the counter row. ON CONFLICT (SQLite and
        # Postgres) lets racing first minters all pass; the losers wait for
        # the winner's row and then take the lock like everyone else.
        session.execute(
            text(
                "INSERT INTO accession_counters (prefix, last_value) "
                "VALUES (:prefix, 0) ON CONFLICT (prefix) DO NOTHING"
            ),
            {"prefix": prefix},
        )
        session.execute(lock, {"prefix": prefix})

    last_value = session.execute(
        text("SELECT last_value FROM accession_counters WHERE prefix = :prefix"),
        {"prefix": prefix},
    ).scalar()
    # Rows written without the counter (scripts, imports) still raise the
    # floor, so their numbers are never handed out again.
    floor = used_accession_floor(session.connection(), prefix)
    number = max(last_value or 0, floor) + 1
    session.execute(
        text(
            "UPDATE accession_counters SET last_value = :value WHERE prefix = :prefix"
        ),
        {"value": number, "prefix": prefix},
    )
    tag = format_accession(prefix, number)
    logger.info("Minted accession %s", tag)
    return tag


def reserve_accession(
    prefix: str, submission_id: Optional[int] = None, session=None
) -> str:
    """Mint a tag and record it in accession_reservations for a staging submission.

    Without a session, minting and reservation commit in a transaction of
    their own, so the reservation holds even if the caller fails later.
    """
    if session is None:
        from src.database.sql_engine import get_starbase_session

        with get_starbase_session() as own_session:
            return reserve_accession(prefix, submission_id, session=own_session)

    tag = mint_accession(session, prefix)
    session.execute(
        text(
            "INSERT INTO accession_reservations "
            "(tag, prefix, submission_id, status, created_at) "
            "VALUES (:tag, :prefix, :submission_id, 'reserved', :now)"
        ),
        {
            "tag": tag,
            "prefix": prefix.upper(),
            "submission_id": submission_id,
            "now": datetime.now(),
        },
    )
    return tag


def consume_reservation(session, tag) -> bool:
    """Mark a reserved tag as used (at promotion). True if a reservation was consumed."""
    base = strip_version(tag)
    if not base:
        return False
    result = session.execute(
        text(
            "UPDATE accession_reservations SET status = 'consumed', consumed_at = :now "
            "WHERE tag = :tag AND status = 'reserved'"
        ),
        {"tag": base, "now": datetime.now()},
    )
    return bool(result.rowcount)


def release_reservation(session, tag) -> bool:
    """Mark a reserved tag as released (its submission was rejected).

    The number stays used: a released tag is never minted again.
    """
    base = strip_version(tag)
    if not base:
        return False
    result = session.execute(
        text(
            "UPDATE accession_reservations SET status = 'released' "
            "WHERE tag = :tag AND status = 'reserved'"
        ),
        {"tag": base},
    )
    return bool(result.rowcount)
