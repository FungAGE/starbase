"""Accession tag parsing, formatting and minting (src/utils/accessions.py)."""

import threading

import pytest
from sqlalchemy import text
from sqlalchemy.orm import sessionmaker

from src.utils.accessions import (
    Accession,
    consume_reservation,
    format_accession,
    max_accession_number,
    mint_accession,
    parse_accession,
    release_reservation,
    reserve_accession,
    strip_version,
)


# ── parsing and formatting ──────────────────────────────────────────────────


@pytest.mark.parametrize(
    "value, expected",
    [
        ("SSB005202", Accession("SSB", 5202)),
        ("SSB0005202", Accession("SSB", 5202)),  # legacy 7-digit SSB
        ("SSB005202.2", Accession("SSB", 5202, 2)),
        (" ssa12 ", Accession("SSA", 12)),
        ("SSA000001.1", Accession("SSA", 1, 1)),
    ],
)
def test_parse_accession(value, expected):
    assert parse_accession(value) == expected


@pytest.mark.parametrize("value", [None, "", "Pending", "SSC000001", "SSA", "SSA1.x"])
def test_parse_accession_rejects_non_accessions(value):
    assert parse_accession(value) is None


def test_tag_and_display_are_canonical_six_digits():
    acc = parse_accession("SSB0005202.3")
    assert acc.tag == "SSB005202"
    assert acc.display == "SSB005202.3"
    assert format_accession("ssa", 42) == "SSA000042"
    assert format_accession("SSB", 1234567) == "SSB1234567"  # wider, not truncated


@pytest.mark.parametrize("prefix, number", [("SSC", 1), ("SSA", 0), ("SSB", -3)])
def test_format_accession_rejects_bad_input(prefix, number):
    with pytest.raises(ValueError):
        format_accession(prefix, number)


def test_strip_version_keeps_stored_padding():
    assert strip_version("SSB0005202.1") == "SSB0005202"
    assert strip_version(" SSA000123.4 ") == "SSA000123"
    assert strip_version("SSA000123") == "SSA000123"
    assert strip_version("not.an.accession") == "not.an.accession"
    assert strip_version(None) is None


def test_max_accession_number_mixes_widths_and_prefixes():
    tags = ["SSB005201", "SSB0005329", "SSA009999", None, "junk", "SSB000010.2"]
    assert max_accession_number(tags, "SSB") == 5329
    assert max_accession_number(tags, "SSA") == 9999
    assert max_accession_number([], "SSA") == 0


# ── minting ─────────────────────────────────────────────────────────────────


def _mint(engine, prefix):
    Session = sessionmaker(bind=engine)
    with Session() as session:
        tag = mint_accession(session, prefix)
        session.commit()
    return tag


def test_mint_starts_above_every_used_number(starbase_db):
    with starbase_db.begin() as conn:
        conn.execute(text("INSERT INTO ships (id, sequence) VALUES (1, 'ACGT')"))
        conn.execute(
            text(
                "INSERT INTO ship_accessions (ship_accession_tag, ship_version_tag, ship_id) "
                "VALUES ('SSB0005329', 1, 1)"
            )
        )
        conn.execute(
            text(
                "INSERT INTO accessions (accession_tag, version_tag) "
                "VALUES ('SSA004403', 1)"
            )
        )
        # A staging submission holds a number that is not in accessions yet.
        conn.execute(
            text(
                "INSERT INTO submissions (seq_contents, seq_filename, accession_tag) "
                "VALUES ('>x\nACGT', 'x.fa', 'SSA004410')"
            )
        )

    assert _mint(starbase_db, "SSB") == "SSB005330"
    assert _mint(starbase_db, "SSA") == "SSA004411"
    assert _mint(starbase_db, "SSA") == "SSA004412"


def test_minted_numbers_are_never_reused(starbase_db):
    first = _mint(starbase_db, "SSA")
    with starbase_db.begin() as conn:
        conn.execute(
            text("INSERT INTO accessions (accession_tag, version_tag) VALUES (:t, 1)"),
            {"t": first},
        )
        conn.execute(text("DELETE FROM accessions WHERE accession_tag = :t"), {"t": first})
    second = _mint(starbase_db, "SSA")
    assert parse_accession(second).number == parse_accession(first).number + 1


def test_rolled_back_mint_frees_the_number(starbase_db):
    Session = sessionmaker(bind=starbase_db)
    with Session() as session:
        tag = mint_accession(session, "SSB")
        session.rollback()
    assert _mint(starbase_db, "SSB") == tag


def test_concurrent_mints_are_unique(starbase_db):
    tags, errors = [], []
    lock = threading.Lock()

    def worker():
        try:
            for _ in range(5):
                tag = _mint(starbase_db, "SSB")
                with lock:
                    tags.append(tag)
        except Exception as exc:  # pragma: no cover - reported below
            errors.append(exc)

    threads = [threading.Thread(target=worker) for _ in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors
    assert len(tags) == 40
    assert len(set(tags)) == 40
    numbers = sorted(parse_accession(t).number for t in tags)
    assert numbers == list(range(1, 41))


# ── reservations ────────────────────────────────────────────────────────────


def test_reserve_consume_release(starbase_db):
    reserved = reserve_accession("SSA", submission_id=None)
    other = reserve_accession("SSA")
    assert reserved != other

    Session = sessionmaker(bind=starbase_db)
    with Session() as session:
        assert consume_reservation(session, reserved + ".1")
        assert not consume_reservation(session, reserved)  # already consumed
        assert release_reservation(session, other)
        session.commit()

    with starbase_db.connect() as conn:
        statuses = dict(
            conn.execute(text("SELECT tag, status FROM accession_reservations")).all()
        )
    assert statuses == {reserved: "consumed", other: "released"}
    # A released number stays retired.
    assert parse_accession(_mint(starbase_db, "SSA")).number == 3
