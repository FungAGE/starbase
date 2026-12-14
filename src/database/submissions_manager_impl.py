"""Local implementation of the public submission queue (table submissions).

Runs on the backend (or a monolith). The frontend reaches it through
src/database/sql_manager.py, which calls the backend API when
BACKEND_API_URL is set, so a split frontend never opens the database.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from sqlalchemy import text, update

from src.config.logging import get_logger
from src.database.models.schema import Submission
from src.database.sql_engine import get_starbase_session

logger = get_logger(__name__)

# Columns a caller may set on a new submission (id is assigned by the database).
SUBMISSION_FIELDS = frozenset(
    column.name for column in Submission.__table__.columns if column.name != "id"
)


def create_submission(fields: Dict[str, Any]) -> int:
    """Insert one submission row and return its id.

    Raises ValueError for a field that is not a submissions column.
    """
    unknown = set(fields) - SUBMISSION_FIELDS
    if unknown:
        raise ValueError(f"Unknown submission fields: {sorted(unknown)}")
    with get_starbase_session() as session:
        submission = Submission(**fields)
        session.add(submission)
        session.flush()
        new_id = submission.id
    logger.debug("Inserted submission %s (%s)", new_id, fields.get("seq_filename"))
    return new_id


def update_submission_record(
    sub_id: int, accession: Optional[str] = None, needs_review: Optional[bool] = None
) -> bool:
    """Set accession_tag and/or needs_review on a submission. True if a row changed."""
    values: Dict[str, Any] = {}
    if accession is not None:
        values["accession_tag"] = accession
    if needs_review is not None:
        values["needs_review"] = bool(needs_review)
    if not values:
        return False
    with get_starbase_session() as session:
        result = session.execute(
            update(Submission).where(Submission.id == sub_id).values(**values)
        )
        return bool(result.rowcount)


def fetch_pending_submissions(limit: int = 50) -> List[Dict[str, Any]]:
    """One row per pending/processed submission group, newest first.

    Rows carry the raw uploader; callers anonymize it before display.
    """
    query = text(
        """
        SELECT
            COALESCE(submission_group_id, CAST(id AS TEXT)) AS submission_group_id,
            MIN(id) AS id,
            COUNT(*) AS ship_count,
            MIN(seq_filename) AS seq_filename,
            MIN(seq_date) AS seq_date,
            MIN(uploader) AS uploader,
            MIN(evidence) AS evidence,
            MIN(genus) AS genus,
            MIN(species) AS species,
            MIN(processing_status) AS processing_status
        FROM submissions
        WHERE processing_status IN ('pending', 'processed')
          AND (needs_review = TRUE OR needs_review IS NULL)
        GROUP BY COALESCE(submission_group_id, CAST(id AS TEXT))
        ORDER BY MIN(id) DESC
        LIMIT :limit
        """
    )
    with get_starbase_session() as session:
        return [dict(row._mapping) for row in session.execute(query, {"limit": limit})]


def fetch_top_contributors(limit: int = 10) -> List[Dict[str, Any]]:
    """Uploaders by number of submissions, most first.

    Rows carry the raw uploader; callers anonymize it before display.
    """
    query = text(
        """
        SELECT
            uploader,
            COUNT(*) AS submission_count,
            MIN(seq_date) AS first_submission,
            MAX(seq_date) AS last_submission
        FROM submissions
        WHERE uploader IS NOT NULL
        GROUP BY uploader
        ORDER BY submission_count DESC
        LIMIT :limit
        """
    )
    with get_starbase_session() as session:
        return [dict(row._mapping) for row in session.execute(query, {"limit": limit})]
