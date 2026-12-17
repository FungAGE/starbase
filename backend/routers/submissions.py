"""REST router for the public submission queue (runs on backend only).

The frontend writes new submissions and reads the queue through these
endpoints, so it never opens the database itself.
"""

from __future__ import annotations

from typing import Any, Dict, Optional

from fastapi import APIRouter, HTTPException, Query
from pydantic import BaseModel

from backend.dependencies import RequireApiKey
from src.database import submissions_manager_impl as submissions_manager

router = APIRouter(
    prefix="/api/submissions", tags=["submissions"], dependencies=[RequireApiKey]
)


class CreateSubmissionBody(BaseModel):
    fields: Dict[str, Any]


@router.post("")
def create_submission(body: CreateSubmissionBody) -> dict[str, Any]:
    try:
        new_id = submissions_manager.create_submission(body.fields)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    return {"id": new_id}


class UpdateSubmissionRecordBody(BaseModel):
    accession: Optional[str] = None
    needs_review: Optional[bool] = None


@router.post("/{sub_id}/record")
def update_submission_record(
    sub_id: int, body: UpdateSubmissionRecordBody
) -> dict[str, Any]:
    updated = submissions_manager.update_submission_record(
        sub_id, accession=body.accession, needs_review=body.needs_review
    )
    return {"updated": updated}


@router.get("/pending")
def fetch_pending_submissions(
    limit: int = Query(50, ge=1, le=500),
) -> list[dict[str, Any]]:
    return submissions_manager.fetch_pending_submissions(limit=limit)


@router.get("/contributors")
def fetch_top_contributors(
    limit: int = Query(10, ge=1, le=100),
) -> list[dict[str, Any]]:
    return submissions_manager.fetch_top_contributors(limit=limit)
