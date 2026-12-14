"""SQL views of the starbase database, as code.

These are the definitions at Alembic head (revisions i2j3k4l5m6n7,
j3k4l5m6n7o8, k4l5m6n7o8p9). Those revisions keep their own frozen copies;
this module is what a fresh database (create_all + stamp head) and the
Postgres baseline use. A revision that changes a view must change it here too.

The SQL is portable between SQLite and Postgres:
- camelCase identifiers are double-quoted (Postgres folds unquoted names to
  lower case, and the tables are created with quoted mixed-case names);
- is_deleted is compared with FALSE, not 0 (Postgres booleans are not ints).
"""

from sqlalchemy import text

SHIPS_WITH_METADATA = """
CREATE VIEW ships_with_metadata AS
SELECT DISTINCT
    j.id AS joined_ship_id,
    j.ship_id,
    j.source,
    j.evidence,
    sa.ship_accession_tag,
    sa.ship_version_tag,
    sa.ship_accession_display,
    j.curated_status,
    j."starshipID",
    sf."elementBegin", sf."elementEnd", sf."elementLength", sf."contigID",
    sf."upDR", sf."downDR",
    t.name, t.genus, t.species, t.family, t."order", t."class", t."taxID", t.strain,
    f."familyName", f.type_element_reference,
    n.navis_name, n.activity AS navis_activity,
    h.haplotype_name, h.activity AS haplotype_activity,
    g.ome, g.version AS genome_version, g."genomeSource", g.citation,
    g.assembly_accession,
    c."captainID",
    a.accession_tag, a.version_tag, a.accession_display,
    s.sequence, s.md5, s.rev_comp_md5, s.type_ship
FROM joined_ships j
LEFT JOIN ships s ON s.id = j.ship_id
LEFT JOIN ship_accessions sa ON sa.ship_id = j.ship_id
LEFT JOIN taxonomy t ON j.tax_id = t.id
LEFT JOIN family_names f ON j.ship_family_id = f.id
LEFT JOIN navis_names n ON j.ship_navis_id = n.id
LEFT JOIN haplotype_names h ON j.ship_haplotype_id = h.id
LEFT JOIN genomes g ON j.genome_id = g.id
LEFT JOIN starship_features sf ON j.ship_id = sf.ship_id
LEFT JOIN captains c ON j.captain_id = c.id
LEFT JOIN accessions a ON j.accession_id = a.id
WHERE j.ship_id IS NOT NULL AND j.is_deleted = FALSE
"""

CAPTAINS_WITH_METADATA = """
CREATE VIEW captains_with_metadata AS
SELECT DISTINCT
    sa.ship_accession_tag,
    sa.ship_version_tag,
    sa.ship_accession_display,
    j.curated_status,
    j."starshipID",
    c.id AS captain_row_id,
    c."captainID",
    c.sequence AS captain_sequence,
    n.navis_name,
    h.haplotype_name,
    a.accession_tag,
    a.version_tag,
    a.accession_display
FROM joined_ships j
LEFT JOIN ship_accessions sa ON sa.ship_id = j.ship_id
LEFT JOIN taxonomy t ON j.tax_id = t.id
LEFT JOIN family_names f ON j.ship_family_id = f.id
LEFT JOIN navis_names n ON j.ship_navis_id = n.id
LEFT JOIN haplotype_names h ON j.ship_haplotype_id = h.id
LEFT JOIN genomes g ON j.genome_id = g.id
LEFT JOIN captains c ON j.captain_id = c.id
LEFT JOIN starship_features sf ON j.ship_id = sf.ship_id
LEFT JOIN accessions a ON j.accession_id = a.id
WHERE j.ship_id IS NOT NULL AND j.is_deleted = FALSE
"""

SHIP_TABLE_VIEW = """
CREATE VIEW ship_table_view AS
SELECT DISTINCT
    js.ship_id,
    js.source,
    js.curated_status,
    sa.ship_accession_tag,
    sa.ship_version_tag,
    sa.ship_accession_display,
    f."familyName",
    t.name,
    a.accession_tag, a.version_tag, a.accession_display
FROM joined_ships js
LEFT JOIN ship_accessions sa ON sa.ship_id = js.ship_id
LEFT JOIN taxonomy t ON js.tax_id = t.id
LEFT JOIN family_names f ON js.ship_family_id = f.id
LEFT JOIN accessions a ON js.accession_id = a.id
WHERE js.ship_id IS NOT NULL AND js.is_deleted = FALSE
"""

# Name -> CREATE VIEW statement, in creation order.
VIEWS = {
    "ships_with_metadata": SHIPS_WITH_METADATA,
    "captains_with_metadata": CAPTAINS_WITH_METADATA,
    "ship_table_view": SHIP_TABLE_VIEW,
}


def drop_views(conn) -> None:
    """Drop every view in VIEWS that exists. conn: a SQLAlchemy Connection."""
    for name in reversed(list(VIEWS)):
        conn.execute(text(f"DROP VIEW IF EXISTS {name}"))


def create_views(conn) -> None:
    """(Re)create every view in VIEWS. conn: a SQLAlchemy Connection."""
    drop_views(conn)
    for sql in VIEWS.values():
        conn.execute(text(sql))
