"""create the secondary indexes and ships.type_ship column in Alembic

Until now, src/database/migrations.create_database_indexes() created part of
these indexes and added ships.type_ship on every boot, outside Alembic, with
SQLite-only SQL (PRAGMA table_info, sqlite_master). The indexes are now
declared on the ORM models (src/database/models/schema.py, _INDEXES). This
revision brings an existing database in line with them, so the runtime pass
can go.

Everything is created only if it is missing: production databases already
have every index and the column.

Revision ID: p9q0r1s2t3u4
Revises: o8p9q0r1s2t3
Create Date: 2026-12-14

"""

from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa


revision: str = "p9q0r1s2t3u4"
down_revision: Union[str, None] = "o8p9q0r1s2t3"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


# Name -> (table, columns). A frozen copy of schema._INDEXES at this revision:
# later edits to the models must not change what this revision did.
INDEXES = {
    "idx_accessions_tag": ("accessions", ["accession_tag"]),
    "idx_annotation_history_annotation_id": ("annotation_history", ["annotation_id"]),
    "idx_annotations_assigned_to": ("annotations", ["assigned_to"]),
    "idx_annotations_flag": ("annotations", ["flag"]),
    "idx_blastp_results_annotation_id": ("blastp_results", ["annotation_id"]),
    "idx_captains_md5": ("captains", ["md5"]),
    "idx_family_names_family": ("family_names", ["familyName"]),
    "idx_family_names_reference": ("family_names", ["type_element_reference"]),
    "idx_gene_features_annotation_id": ("gene_features", ["annotation_id"]),
    "idx_gene_features_joined_ship_id": ("gene_features", ["joined_ship_id"]),
    "idx_genomes_taxonomy_id": ("genomes", ["taxonomy_id"]),
    "idx_gff_accession_id": ("gff", ["accession_id"]),
    "idx_gff_ship_id": ("gff", ["ship_id"]),
    "idx_hhsearch_results_annotation_id": ("hhsearch_results", ["annotation_id"]),
    "idx_interpro_results_annotation_id": ("interpro_results", ["annotation_id"]),
    "idx_joined_ships_accession_id": ("joined_ships", ["accession_id"]),
    "idx_joined_ships_curated": ("joined_ships", ["curated_status"]),
    "idx_joined_ships_genome_id": ("joined_ships", ["genome_id"]),
    "idx_joined_ships_ship_family_id": ("joined_ships", ["ship_family_id"]),
    "idx_joined_ships_ship_haplotype_id": ("joined_ships", ["ship_haplotype_id"]),
    "idx_joined_ships_ship_id": ("joined_ships", ["ship_id"]),
    "idx_joined_ships_ship_navis_id": ("joined_ships", ["ship_navis_id"]),
    "idx_joined_ships_tax_id": ("joined_ships", ["tax_id"]),
    "idx_rpsblast_results_annotation_id": ("rpsblast_results", ["annotation_id"]),
    "idx_ship_accessions_ship_id": ("ship_accessions", ["ship_id"]),
    "idx_ship_accessions_tag": ("ship_accessions", ["ship_accession_tag"]),
    "idx_ship_quality_tags_joined_ship_id": ("ship_quality_tags", ["joined_ship_id"]),
    "idx_ship_quality_tags_tag_type": ("ship_quality_tags", ["tag_type"]),
    "idx_ships_accession_id": ("ships", ["accession_id"]),
    "idx_starfish_elements_genome_id": ("starfish_elements", ["genome_id"]),
    "idx_starfish_elements_run_id": ("starfish_elements", ["run_id"]),
    "idx_starfish_run_genomes_run_id": ("starfish_run_genomes", ["run_id"]),
    "idx_starfish_runs_status": ("starfish_runs", ["status"]),
    "idx_starship_features_accession_id": ("starship_features", ["accession_id"]),
    "idx_starship_features_ship_id": ("starship_features", ["ship_id"]),
    "idx_starship_features_starshipID": ("starship_features", ["starshipID"]),
    "idx_taxonomy_name": ("taxonomy", ["name"]),
    "idx_taxonomy_species": ("taxonomy", ["species"]),
    "idx_taxonomy_taxid": ("taxonomy", ["taxID"]),
}


def upgrade() -> None:
    inspector = sa.inspect(op.get_bind())
    tables = set(inspector.get_table_names())

    if "ships" in tables:
        ship_columns = {col["name"] for col in inspector.get_columns("ships")}
        if "type_ship" not in ship_columns:
            op.add_column("ships", sa.Column("type_ship", sa.String(), nullable=True))

    for name, (table, columns) in INDEXES.items():
        if table not in tables:
            continue
        existing = {ix["name"] for ix in inspector.get_indexes(table)}
        if name not in existing:
            op.create_index(name, table, columns)


def downgrade() -> None:
    # The indexes and the column existed before this revision on every
    # production database (created at runtime), so downgrade leaves them.
    pass
