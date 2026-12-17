"""Schema setup for the starbase database: Alembic upgrade, or create on a fresh database.

Works on any SQLAlchemy dialect (SQLite now, Postgres after the migration):
the URL comes from settings.STARBASE_DATABASE_URL (DATABASE_URL env var, or
the SQLite file under DATA_DIR).

Run it once per deploy, before the web workers start (start-script.sh,
backend/start-script.sh), never from every worker.
"""

import os

from sqlalchemy import inspect

from src.config.logging import get_logger

logger = get_logger(__name__)


def alembic_config(url=None):
    """Alembic Config for the starbase database (or for url, if given)."""
    from alembic.config import Config
    from src.config.settings import PROJECT_ROOT, STARBASE_DATABASE_URL

    cfg = Config(os.path.join(PROJECT_ROOT, "alembic.ini"))
    # ConfigParser interpolation: a literal % in a password must be doubled.
    cfg.set_main_option(
        "sqlalchemy.url", str(url or STARBASE_DATABASE_URL).replace("%", "%%")
    )
    # Tells alembic/env.py not to replace this URL with DATABASE_URL.
    cfg.attributes["explicit_url"] = True
    return cfg


def _is_fresh_database(engine) -> bool:
    """True if the database has no tables at all."""
    return not inspect(engine).get_table_names()


def run_alembic_migrations():
    """Bring the starbase database schema to Alembic head.

    A fresh (empty) database is built straight from the models and stamped
    at head; replaying the SQLite-era revision history is neither needed nor
    portable.
    """
    from alembic import command
    from src.config.database import starbase_engine

    cfg = alembic_config()
    target = starbase_engine.url.render_as_string(hide_password=True)

    if _is_fresh_database(starbase_engine):
        from src.database.models.schema import Base
        from src.database.views import create_views

        logger.info("Fresh database at %s -- creating schema directly", target)
        Base.metadata.create_all(starbase_engine)
        with starbase_engine.begin() as conn:
            create_views(conn)
        command.stamp(cfg, "head")
        logger.info("Fresh database schema created and stamped at head")
        return

    logger.info("Running Alembic migrations on %s", target)
    command.upgrade(cfg, "head")
    logger.info("Alembic migrations complete")
