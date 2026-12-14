"""Local implementation of the admin submission process/promote workflow.

Runs on backend only (or monolith local-debug). Imported directly by
backend/routers/admin.py -- no HTTP hop server-side. Mirrors the
sql_manager.py / sql_manager_impl.py split.

promote_submission runs in one transaction: it claims the staging row
(compare-and-set on processing_status), inserts into the main tables through
SubmissionProcessor with the same session, and consumes the accession
reservation. Either all of it commits or none of it does, and a second
promote of the same submission finds nothing to claim.
"""

from src.config.logging import get_logger
from src.database.sql_engine import get_starbase_session, get_submissions_session
from sqlalchemy import text

logger = get_logger(__name__)


def process_submissions(sub_ids: list) -> list:
    """Run the staging process step (accession + classification) for each
    submission id, sequentially so later ones see earlier ones' results."""
    from src.utils.web_submission_adapter import process_staging_submissions_ordered

    return process_staging_submissions_ordered(sub_ids)


def promote_submission(sub_id: int):
    """
    Load a staging submission and insert it into the main starbase DB via
    perform_database_insertion (SubmissionProcessor).

    Returns (success: bool, accession: str|None, error: str|None).
    """
    from src.utils.accessions import consume_reservation
    from src.utils.web_submission_adapter import (
        perform_database_insertion,
        parse_submission_fasta,
    )

    try:
        with get_submissions_session() as session:
            row = session.execute(
                text("SELECT * FROM submissions WHERE id = :id"), {"id": sub_id}
            ).fetchone()

        if not row:
            return False, None, f"Submission {sub_id} not found"

        row = dict(row._mapping)

        if row.get("processing_status") != "processed":
            return (
                False,
                None,
                f"Submission {sub_id} must be processed before promotion "
                f"(current status: {row.get('processing_status') or 'pending'})",
            )

        if not row.get("seq_contents"):
            return False, None, "No sequence data stored in this submission"

        staging_accession = str(row.get("accession_tag") or "").strip()
        if not staging_accession:
            return (
                False,
                None,
                f"Submission {sub_id} has no accession_tag; run Process first",
            )

        seq_id, sequence = parse_submission_fasta(row["seq_contents"])

        strand = row.get("shipstrand") or "+"
        processed_data = {
            "sequence": sequence,
            "starshipID": seq_id,
            "evidence": row.get("evidence") or "",
            "source": "web_submission_promoted",
            "genus": row.get("genus") or "",
            "species": row.get("species") or "",
            "strain": row.get("strain") or None,
            "contig_id": row.get("hostchr") or "",
            "assembly_accession": row.get("assembly_accession") or None,
            "element_start": row.get("shipstart"),
            "element_end": row.get("shipend"),
            "element_strand": strand,
            "curator": row.get("uploader") or "",
            "curated_status": "curated",
            "notes": row.get("comment") or "",
            "trust_staging": True,
            "staging_accession_tag": staging_accession,
        }

        if row.get("classification_family") or row.get("classification_navis"):
            processed_data["classification"] = {
                "family": row.get("classification_family"),
                "navis": row.get("classification_navis"),
                "haplotype": row.get("classification_haplotype"),
                "source": row.get("classification_source"),
                "closest_match": row.get("closest_match"),
                "confidence": row.get("classification_confidence"),
            }
            if row.get("classification_family"):
                processed_data["ship_family"] = row["classification_family"]
            if row.get("classification_navis"):
                processed_data["ship_navis"] = row["classification_navis"]
            if row.get("classification_haplotype"):
                processed_data["ship_haplotype"] = row["classification_haplotype"]

        with get_starbase_session() as session:
            # Claim the row first. Only one promote can move it from
            # 'processed' to 'promoted'; the claim also takes the write lock
            # (SQLite) or row lock (Postgres) for the rest of the transaction.
            claimed = session.execute(
                text(
                    """
                    UPDATE submissions
                    SET needs_review = FALSE, processing_status = 'promoted'
                    WHERE id = :id AND processing_status = 'processed'
                    """
                ),
                {"id": sub_id},
            ).rowcount
            if not claimed:
                return (
                    False,
                    None,
                    f"Submission {sub_id} was already promoted or changed "
                    f"by another request",
                )

            result = perform_database_insertion(
                processed_data,
                anno_contents=row.get("anno_contents"),
                anno_filename=row.get("anno_filename"),
                anno_date=None,
                seq_date=0,
                session=session,
            )
            consume_reservation(session, staging_accession)
            # Leaving the with block commits everything at once; an
            # exception rolls back the claim and the inserts together.

        logger.info(
            "Promoted submission %s → accession %s", sub_id, result["accession"]
        )
        return True, result["accession"], None

    except Exception as exc:
        logger.error("Promotion failed for submission %s: %s", sub_id, exc)
        return False, None, str(exc)
