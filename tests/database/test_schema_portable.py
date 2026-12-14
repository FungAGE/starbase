"""Fresh-database schema, views and dialect-neutral helpers."""

import sqlalchemy.exc
from sqlalchemy import inspect, text

from src.config.database import is_transient_db_error, make_engine
from src.database.admin_table_config import sql_col_ref
from src.database.models.schema import Base
from src.database.views import VIEWS


def test_fresh_schema_has_views_indexes_and_display_columns(starbase_db):
    insp = inspect(starbase_db)
    assert set(VIEWS) <= set(insp.get_view_names())
    assert "idx_joined_ships_ship_id" in {
        ix["name"] for ix in insp.get_indexes("joined_ships")
    }

    with starbase_db.begin() as conn:
        conn.execute(text("INSERT INTO ships (id, sequence) VALUES (1, 'ACGT')"))
        conn.execute(
            text(
                "INSERT INTO accessions (id, accession_tag, version_tag) "
                "VALUES (1, 'SSA000001', 2), (2, 'SSA000002.1', 1)"
            )
        )
        conn.execute(
            text(
                "INSERT INTO ship_accessions (ship_accession_tag, ship_version_tag, ship_id) "
                "VALUES ('SSB000001', 3, 1)"
            )
        )
        conn.execute(
            text(
                'INSERT INTO joined_ships (id, "starshipID", ship_id, accession_id, is_deleted) '
                "VALUES (1, 'live', 1, 1, FALSE), (2, 'gone', 1, 1, TRUE)"
            )
        )
        displays = conn.execute(
            text("SELECT accession_display FROM accessions ORDER BY id")
        ).scalars().all()
        rows = conn.execute(
            text(
                'SELECT "starshipID", accession_display, ship_accession_display '
                "FROM ships_with_metadata"
            )
        ).all()

    assert displays == ["SSA000001.2", "SSA000002.1"]
    # Soft-deleted rows are filtered; camelCase column names keep their case.
    assert [tuple(r) for r in rows] == [("live", "SSA000001.2", "SSB000001.3")]


def test_foreign_keys_are_enforced_on_app_connections(starbase_db):
    try:
        with starbase_db.begin() as conn:
            conn.execute(
                text('INSERT INTO joined_ships ("starshipID", ship_id) VALUES (\'x\', 999)')
            )
    except sqlalchemy.exc.IntegrityError:
        return
    raise AssertionError("insert with a dangling ship_id was accepted")


def test_create_all_matches_metadata(tmp_path):
    engine = make_engine(f"sqlite:///{tmp_path / 'x.sqlite'}", echo=False)
    Base.metadata.create_all(engine)
    assert set(Base.metadata.tables) <= set(inspect(engine).get_table_names())
    engine.dispose()


def test_sql_col_ref_double_quotes():
    assert sql_col_ref("familyName") == '"familyName"'
    assert sql_col_ref("order") == '"order"'
    assert sql_col_ref('we"ird') == '"we""ird"'


def _dbapi_error(message, invalidated=False):
    return sqlalchemy.exc.OperationalError(
        "SELECT 1", {}, Exception(message), connection_invalidated=invalidated
    )


def test_transient_errors_are_retried_and_others_are_not():
    assert is_transient_db_error(_dbapi_error("database is locked"))
    assert is_transient_db_error(_dbapi_error("deadlock detected"))
    assert is_transient_db_error(_dbapi_error("anything", invalidated=True))
    assert not is_transient_db_error(_dbapi_error("no such table: ships"))
    assert not is_transient_db_error(ValueError("database is locked"))
