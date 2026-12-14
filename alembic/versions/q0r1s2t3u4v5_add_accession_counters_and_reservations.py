"""add accession_counters and accession_reservations

Accession numbers used to be minted as "max + 1" over a snapshot (SSA: a
filtered DataFrame of the ships view; SSB: MAX over ship_accessions with
%07d padding), with no lock and no record between Process and Promote. Two
submissions could get the same number, and the next SSA computed from the
view (SSA004400) already existed.

accession_counters holds the last number handed out per prefix; minting
(src/utils/accessions.mint_accession) locks the row, so concurrent writers
get distinct numbers, and numbers are never reused. accession_reservations
records tags minted for staging submissions at Process time.

The counters are seeded with the largest number found in every table that
holds tags (live, archived and staging), so no number already seen is
handed out again.

Revision ID: q0r1s2t3u4v5
Revises: p9q0r1s2t3u4
Create Date: 2026-12-14

"""

import re
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa


revision: str = "q0r1s2t3u4v5"
down_revision: Union[str, None] = "p9q0r1s2t3u4"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

_TAG_RE = re.compile(r"^\s*(SS[AB])0*(\d+)", re.IGNORECASE)

# Frozen copy of the tag sources at this revision.
_TAG_SOURCES = [
    ("accessions", "accession_tag"),
    ("accessions_archive", "accession_tag"),
    ("accessions_archive", "new_accession_tag"),
    ("ship_accessions", "ship_accession_tag"),
    ("submissions", "accession_tag"),
    ("submissions", "ship_accession_tag"),
]


def upgrade() -> None:
    bind = op.get_bind()
    tables = set(sa.inspect(bind).get_table_names())

    if "accession_counters" not in tables:
        op.create_table(
            "accession_counters",
            sa.Column("prefix", sa.String(3), primary_key=True),
            sa.Column("last_value", sa.Integer(), nullable=False, server_default="0"),
        )
    if "accession_reservations" not in tables:
        op.create_table(
            "accession_reservations",
            sa.Column("tag", sa.String(20), primary_key=True),
            sa.Column("prefix", sa.String(3), nullable=False),
            sa.Column(
                "submission_id",
                sa.Integer(),
                sa.ForeignKey("submissions.id", ondelete="SET NULL"),
                nullable=True,
            ),
            sa.Column(
                "status", sa.String(20), nullable=False, server_default="reserved"
            ),
            sa.Column(
                "created_at",
                sa.DateTime(),
                nullable=False,
                server_default=sa.func.now(),
            ),
            sa.Column("consumed_at", sa.DateTime(), nullable=True),
        )
        op.create_index(
            "idx_accession_reservations_submission_id",
            "accession_reservations",
            ["submission_id"],
        )

    floors = {"SSA": 0, "SSB": 0}
    for table, column in _TAG_SOURCES:
        if table not in tables:
            continue
        columns = {c["name"] for c in sa.inspect(bind).get_columns(table)}
        if column not in columns:
            continue
        for (tag,) in bind.execute(sa.text(f'SELECT "{column}" FROM {table}')):
            match = _TAG_RE.match(str(tag)) if tag is not None else None
            if match:
                prefix = match.group(1).upper()
                floors[prefix] = max(floors[prefix], int(match.group(2)))

    counters = sa.table(
        "accession_counters", sa.column("prefix"), sa.column("last_value")
    )
    existing = {
        row[0]: row[1]
        for row in bind.execute(sa.text("SELECT prefix, last_value FROM accession_counters"))
    }
    for prefix, floor in floors.items():
        if prefix in existing:
            if floor > (existing[prefix] or 0):
                bind.execute(
                    counters.update()
                    .where(counters.c.prefix == prefix)
                    .values(last_value=floor)
                )
        else:
            bind.execute(counters.insert().values(prefix=prefix, last_value=floor))


def downgrade() -> None:
    op.drop_index(
        "idx_accession_reservations_submission_id",
        table_name="accession_reservations",
    )
    op.drop_table("accession_reservations")
    op.drop_table("accession_counters")
