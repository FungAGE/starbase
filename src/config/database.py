from src.config.settings import (
    DB_PATHS,
    IS_DEV,
    SQLITE_FOREIGN_KEYS,
    STARBASE_DATABASE_URL,
)
from sqlalchemy import create_engine, event
from sqlalchemy.engine import make_url
from sqlalchemy.pool import QueuePool
from sqlalchemy.orm import sessionmaker
import sqlalchemy.exc

from tenacity import (
    retry,
    stop_after_attempt,
    wait_exponential,
    retry_if_exception,
)

from src.config.logging import get_logger

logger = get_logger(__name__)

DATABASE_URLS = {
    # starbase and submissions share one database (and one engine): the
    "starbase": STARBASE_DATABASE_URL,
    "submissions": STARBASE_DATABASE_URL,
    "telemetry": f"sqlite:///{DB_PATHS['telemetry']}",
}


def is_sqlite_url(url) -> bool:
    return make_url(str(url)).get_backend_name() == "sqlite"


def _set_sqlite_pragmas(dbapi_connection, _connection_record):
    """Per-connection SQLite settings for the app engines.

    busy_timeout makes concurrent writers wait for the lock instead of failing
    at once with "database is locked". WAL lets readers run during a write.
    foreign_keys turns on FK enforcement (off by default in SQLite).
    """
    cursor = dbapi_connection.cursor()
    try:
        cursor.execute("PRAGMA busy_timeout=30000")
        cursor.execute("PRAGMA journal_mode=WAL")
        if SQLITE_FOREIGN_KEYS:
            cursor.execute("PRAGMA foreign_keys=ON")
    finally:
        cursor.close()


def make_engine(url, **overrides):
    """Create an app engine for url with the project's pool and dialect settings."""
    kwargs = dict(
        poolclass=QueuePool,
        # Per process. 4 uvicorn workers + celery must stay well under
        # Postgres max_connections (100 by default).
        pool_size=5,
        max_overflow=5,
        pool_timeout=30,
        pool_recycle=1800,
        pool_pre_ping=True,
        echo=IS_DEV,
    )
    sqlite = is_sqlite_url(url)
    if sqlite:
        kwargs["connect_args"] = {"check_same_thread": False}
    kwargs.update(overrides)
    engine = create_engine(url, **kwargs)
    if sqlite:
        event.listen(engine, "connect", _set_sqlite_pragmas)
    return engine


starbase_engine = make_engine(DATABASE_URLS["starbase"])
submissions_engine = starbase_engine
telemetry_engine = make_engine(DATABASE_URLS["telemetry"])

engines = {
    "starbase": starbase_engine,
    "submissions": submissions_engine,
    "telemetry": telemetry_engine,
}

# Create session factories
StarbaseSession = sessionmaker(bind=starbase_engine)
SubmissionSession = sessionmaker(bind=submissions_engine)
TelemetrySession = sessionmaker(bind=telemetry_engine)


# Messages of errors that go away on retry: lock contention (SQLite),
# dropped connections, deadlocks and serialization failures (Postgres).
_TRANSIENT_ERROR_MARKERS = (
    "database is locked",
    "database is busy",
    "deadlock detected",
    "could not serialize access",
    "could not connect",
    "connection refused",
    "server closed the connection",
    "terminating connection",
)


def is_transient_db_error(exc) -> bool:
    """True if exc is a database error that a retry can fix.

    Other OperationalErrors (no such table, bad SQL) fail the same way every
    time, so retrying them only delays the error.
    """
    if not isinstance(exc, sqlalchemy.exc.DBAPIError):
        return False
    if exc.connection_invalidated:
        return True
    message = str(getattr(exc, "orig", exc)).lower()
    return any(marker in message for marker in _TRANSIENT_ERROR_MARKERS)


def db_retry_decorator(additional_retry_exceptions=()):
    """Retry a database operation on transient errors.

    Wrap only a function that runs whole transactions of its own (opens and
    commits its own session), so a retry repeats the complete unit of work.

    Args:
        additional_retry_exceptions: Tuple of additional exceptions to retry on
    """
    additional = tuple(additional_retry_exceptions)

    def _should_retry(exc):
        return is_transient_db_error(exc) or (
            bool(additional) and isinstance(exc, additional)
        )

    return retry(
        stop=stop_after_attempt(3),
        wait=wait_exponential(multiplier=1, min=4, max=10),
        retry=retry_if_exception(_should_retry),
        reraise=True,
        before_sleep=lambda retry_state: logger.warning(
            f"Retrying database operation after error: {retry_state.outcome.exception()}"
        ),
    )


def check_database_connection(database_name="starbase"):
    """Verify the submissions database is accessible and properly configured."""
    from sqlalchemy import text
    from src.database.sql_engine import (
        get_starbase_session,
        get_submissions_session,
        get_telemetry_session,
    )

    try:
        if database_name == "starbase":
            with get_starbase_session() as session:
                result = session.execute(
                    text("SELECT COUNT(*) FROM joined_ships")
                ).scalar()
                logger.info(f"Starbase database check passed. Current ships: {result}")
                return True
        elif database_name == "submissions":
            with get_submissions_session() as session:
                result = session.execute(
                    text("SELECT COUNT(*) FROM submissions")
                ).scalar()
                logger.info(
                    f"Submissions database check passed. Current submissions: {result}"
                )
                return True
        elif database_name == "telemetry":
            with get_telemetry_session() as session:
                result = session.execute(
                    text("SELECT COUNT(*) FROM request_logs")
                ).scalar()
                logger.info(
                    f"Telemetry database check passed. Current telemetry: {result}"
                )
                return True
    except Exception as e:
        logger.error(f"Database check failed: {str(e)}")
        return False
