"""promote_submission: one transaction, compare-and-set on processing_status."""

from unittest.mock import patch

from sqlalchemy import text

from src.database.admin_submissions_manager_impl import promote_submission
from src.utils.accessions import reserve_accession

FASTA = ">ship1\nACGTACGTACGT\n"


def _add_processed_submission(engine, accession_tag):
    with engine.begin() as conn:
        return conn.execute(
            text(
                "INSERT INTO submissions (seq_contents, seq_filename, uploader, "
                "accession_tag, needs_review, processing_status) "
                "VALUES (:seq, 'ship1.fa', 'a@b.org', :tag, TRUE, 'processed') "
                "RETURNING id"
            ),
            {"seq": FASTA, "tag": accession_tag},
        ).scalar()


def _status(engine, sub_id):
    with engine.connect() as conn:
        return conn.execute(
            text("SELECT processing_status FROM submissions WHERE id = :id"),
            {"id": sub_id},
        ).scalar()


def _reservation_status(engine, tag):
    with engine.connect() as conn:
        return conn.execute(
            text("SELECT status FROM accession_reservations WHERE tag = :t"),
            {"t": tag},
        ).scalar()


def _fake_insertion(processed_data, session=None, **_kwargs):
    """Stand-in for perform_database_insertion: writes in the caller's session."""
    session.execute(
        text("INSERT INTO accessions (accession_tag, version_tag) VALUES (:t, 1)"),
        {"t": processed_data["staging_accession_tag"]},
    )
    return {"accession": processed_data["staging_accession_tag"]}


def test_promote_commits_claim_insert_and_reservation_together(starbase_db):
    tag = reserve_accession("SSA")
    sub_id = _add_processed_submission(starbase_db, tag)

    with patch(
        "src.utils.web_submission_adapter.perform_database_insertion",
        side_effect=_fake_insertion,
    ):
        ok, accession, error = promote_submission(sub_id)

    assert (ok, accession, error) == (True, tag, None)
    assert _status(starbase_db, sub_id) == "promoted"
    assert _reservation_status(starbase_db, tag) == "consumed"


def test_second_promote_is_a_no_op(starbase_db):
    tag = reserve_accession("SSA")
    sub_id = _add_processed_submission(starbase_db, tag)

    with patch(
        "src.utils.web_submission_adapter.perform_database_insertion",
        side_effect=_fake_insertion,
    ) as insertion:
        assert promote_submission(sub_id)[0] is True
        ok, _accession, error = promote_submission(sub_id)

    assert ok is False
    assert "must be processed" in error or "already promoted" in error
    assert insertion.call_count == 1
    with starbase_db.connect() as conn:
        assert conn.execute(text("SELECT COUNT(*) FROM accessions")).scalar() == 1


def test_failed_insert_rolls_back_the_claim(starbase_db):
    tag = reserve_accession("SSA")
    sub_id = _add_processed_submission(starbase_db, tag)

    def failing_insertion(processed_data, session=None, **_kwargs):
        _fake_insertion(processed_data, session=session)
        raise RuntimeError("boom")

    with patch(
        "src.utils.web_submission_adapter.perform_database_insertion",
        side_effect=failing_insertion,
    ):
        ok, _accession, error = promote_submission(sub_id)

    assert ok is False and "boom" in error
    assert _status(starbase_db, sub_id) == "processed"
    assert _reservation_status(starbase_db, tag) == "reserved"
    with starbase_db.connect() as conn:
        assert conn.execute(text("SELECT COUNT(*) FROM accessions")).scalar() == 0
