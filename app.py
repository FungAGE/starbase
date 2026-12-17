import os
import threading

from flask import Flask, request
from flask_compress import Compress
from werkzeug.middleware.proxy_fix import ProxyFix
import dash
import dash_mantine_components as dmc
import dash_bootstrap_components as dbc
from dash import Dash, html, dcc, _dash_renderer

from src.config.settings import IS_DEV, BACKEND_API_URL
from src.components import navmenu
from src.components.ui import create_footer
from src.config.cache import cache, cache_dir, cleanup_old_cache
from src.api import register_routes
from src.config.limiter import limiter
from src.config.logging import get_logger
from src.telemetry.utils import get_client_ip
from src.telemetry.tasks import log_request_task, update_ip_locations_task
from src.config.celery_config import run_task, celery

from src.config import backend_client
from src.config.sentry import init_sentry


logger = get_logger(__name__)

server = Flask(__name__)
server.wsgi_app = ProxyFix(server.wsgi_app, x_for=1, x_proto=1)
Compress(server)

# Prefer Redis when an external service is configured. SciLifeLab Serve runs a
# single container, so fall back to its shared pod filesystem rather than a
# nonexistent redis-frontend hostname.
_redis_url = os.getenv("REDIS_URL", "")
cache_config = {
    "MAX_CONTENT_LENGTH": 50
    * 1024
    * 1024,  # 50MB limit (BLAST accepts large FASTA uploads)
    "CACHE_TYPE": "RedisCache" if _redis_url else "FileSystemCache",
    "CACHE_DIR": cache_dir,
    "CACHE_DEFAULT_TIMEOUT": 300,
    "SEND_FILE_MAX_AGE_DEFAULT": 0,
    "COMPRESS_MIMETYPES": ["text/html", "text/css", "application/javascript"],
    "COMPRESS_LEVEL": 6,
    "COMPRESS_ALGORITHM": ["gzip", "br"],
}
if _redis_url:
    cache_config["CACHE_REDIS_URL"] = _redis_url

if not IS_DEV:
    secret_key = os.getenv("SECRET_KEY")
    if secret_key:
        server.config["SECRET_KEY"] = secret_key
    else:
        logger.warning(
            "SECRET_KEY not set. Flask sessions may be insecure. Set SECRET_KEY in production."
        )

server.config.update(cache_config)

cache.init_app(server)
limiter.init_app(server)
register_routes(server, limiter)
_dash_renderer._set_react_version("18.2.0")

external_stylesheets = [
    "https://cdn.jsdelivr.net/npm/@mantine/core@7.11.0/styles.css",
    "https://cdn.jsdelivr.net/npm/@mantine/dates@7.11.0/styles.css",
    "https://cdn.jsdelivr.net/npm/@mantine/code-highlight@7.11.0/styles.css",
    "https://cdn.jsdelivr.net/npm/@mantine/charts@7.11.0/styles.css",
    "https://cdn.jsdelivr.net/npm/@mantine/carousel@7.11.0/styles.css",
    "https://cdn.jsdelivr.net/npm/@mantine/notifications@7.11.0/styles.css",
    "https://cdn.jsdelivr.net/npm/@mantine/nprogress@7.11.0/styles.css",
    dbc.icons.BOOTSTRAP,
    dbc.themes.BOOTSTRAP,
    "/assets/styles.css",
    "https://cdn.jsdelivr.net/npm/tabulator-tables@6.2.5/dist/css/tabulator.min.css",
    "https://cdn.jsdelivr.net/npm/ag-grid-community@30.0.0/styles/ag-grid.css",
    "https://cdn.jsdelivr.net/npm/ag-grid-community@30.0.0/styles/ag-theme-alpine.css",
]

external_scripts = [
    "/assets/js/dash-fetch-error-handler.js",  # Show error when callback requests fail (413, timeout, etc.)
    "https://code.jquery.com/jquery-2.2.4.min.js",
    "https://cdn.jsdelivr.net/bootstrap/3.3.6/js/bootstrap.min.js",
    "https://cdn.jsdelivr.net/npm/tabulator-tables@6.2.5/dist/js/tabulator.min.js",
    "https://cdn.jsdelivr.net/npm/micromodal/dist/micromodal.min.js",
    "https://d3js.org/d3.v6.min.js",
    "/assets/js/clustermap.min.js",
    "/assets/js/universal-modal.js",
    "/assets/js/blaster.min.woaln.js",
]

app = Dash(
    __name__,
    server=server,
    use_pages=True,
    pages_folder="src/pages",
    suppress_callback_exceptions=True,
    title="starbase",
    external_stylesheets=external_stylesheets,
    external_scripts=external_scripts,
    meta_tags=[{"name": "viewport", "content": "width=device-width, initial-scale=1"}],
    update_title=None,
)

# Enable dev tools after initialization (only for local development)
if IS_DEV:
    app.enable_dev_tools(
        dev_tools_props_check=True,
        dev_tools_ui=True,
        dev_tools_hot_reload=True,
        dev_tools_hot_reload_interval=10000,
        dev_tools_silence_routes_logging=False,
        dev_tools_prune_errors=False,
    )


def _boot_update_ip_locations():
    """Run the IP geolocation update off the boot path.

    Errors are logged and dropped: stale telemetry coordinates are not worth
    a dead pod, and the daily beat schedule retries.
    """
    with server.app_context():
        try:
            run_task(update_ip_locations_task)
        except Exception as e:
            logger.error(f"Boot IP location update failed (non-fatal): {e}")


def initialize_app():
    """Initialize app components and perform setup tasks."""
    with server.app_context():
        init_sentry()
        cleanup_old_cache()
        from src.telemetry.utils import (
            initialize_ip_locations_table,
            initialize_request_logs_table,
        )

        initialize_request_logs_table()
        initialize_ip_locations_table()

        # Telemetry lives on this pod whether or not the backend split is
        # active, so geolocation has to run here either way. It must not run
        # on the boot path: run_task() only hands work to Celery when
        # CELERY_ENABLED is true, and otherwise calls the task inline, where
        # each lookup costs a 1.5s rate-limit sleep plus up to three 5s
        # provider timeouts. uvicorn binds :8000 only after this import
        # finishes, so an inline run makes the pod unreachable (502 at the
        # ingress) for the length of the backlog. A daemon thread keeps the
        # work off that path under every CELERY_ENABLED setting.
        if not IS_DEV:
            threading.Thread(
                target=_boot_update_ip_locations,
                name="boot-update-ip-locations",
                daemon=True,
            ).start()

        if not backend_client.is_configured():
            # Reached only when BACKEND_API_URL is unset, i.e. this pod serves
            # data from its own sqlite. A migration failure here means the
            # schema does not match the code, so let it propagate and fail the
            # boot: a pod that starts on a half-migrated schema serves wrong
            # data or runtime SQL errors instead of being rolled back.
            # start-script.sh runs the migrations once before uvicorn forks
            # its workers and sets STARBASE_MIGRATIONS_DONE. Other entry points
            # (python app.py, tests) still migrate here.
            if os.environ.get("STARBASE_MIGRATIONS_DONE") != "1":
                from src.database.migrations import run_alembic_migrations

                run_alembic_migrations()

            if not IS_DEV:
                try:
                    from src.database.blastdb import create_dbs

                    logger.info("Rebuilding BLAST databases on startup...")
                    create_dbs()
                    logger.info("BLAST databases rebuilt successfully on startup")
                except Exception as e:
                    logger.error(f"Failed to rebuild BLAST databases on startup: {e}")
        else:
            logger.info(
                "Backend split active (%s); skipping local starbase/BLAST init",
                BACKEND_API_URL,
            )

        # Initialize Celery with Flask app context (when available)
        if celery is not None:
            celery.conf.update(
                task_always_eager=False,  # Ensure tasks run asynchronously
                task_eager_propagates=True,
            )
            logger.info("Celery initialized successfully")


def serve_app_layout():
    """Define the layout of the Dash app."""
    return dmc.MantineProvider(
        html.Div(
            [
                dmc.NotificationProvider(position="bottom-right"),
                html.Div(id="notifications-container"),
                dcc.Location(id="url", refresh=False),
                navmenu.navmenu(),
                html.Div(
                    dash.page_container,
                    style={
                        "flex": "1",
                        "paddingBottom": "3.5rem",  # Space for fixed footer
                    },
                ),
                create_footer(),
            ],
            style={
                "display": "flex",
                "flexDirection": "column",
                "minHeight": "100vh",
            },
        )
    )


@app.server.before_request
def log_request_hook():
    """Log incoming requests via Celery/direct call."""
    try:
        if request.path.startswith(("/static/", "/_dash-", "/_reload-hash")):
            return
        client_ip = get_client_ip()
        run_task(log_request_task, client_ip, request.path)
    except Exception as e:
        logger.error(f"Error logging telemetry: {str(e)}")


app.layout = serve_app_layout


def _warm_dash_component_registry():
    """Populate app.registered_paths at import, in every uvicorn worker.

    Dash fills registered_paths only in _generate_scripts_html() and
    _generate_css_dist_html(), which run inside _setup_server() -- a
    before_request hook. _setup_server() sets its _got_first_request flag
    before doing that work and returns early ever after, so if the layout
    render it performs first raises, the worker is left with an empty
    registry and serves 500 for every /_dash-component-suites/* request
    until some later index render happens to repopulate it. The browser
    gets no JS in that window and the page is dead.

    serve_app_layout() is a callable layout, so Dash defers it to that
    first request rather than invoking it at assignment, which is what
    exposes us to this. Warm the registry here instead: once populated at
    import, asset requests are served correctly no matter what any single
    layout render does. Uses Dash internals, so recheck on a dash upgrade
    (pinned to 2.16.1 in frontend/environment.yaml).
    """
    with server.test_request_context("/"):
        try:
            app._setup_server()
        except Exception as e:
            # Keep assets serving even if the layout itself is broken: these
            # two calls are what register the paths, and _setup_server() does
            # them after the layout render that just failed.
            logger.error(f"Dash setup failed during registry warm-up: {e}")
            app._generate_scripts_html()
            app._generate_css_dist_html()


_warm_dash_component_registry()

with server.app_context():
    initialize_app()

if __name__ == "__main__":
    app.run_server(debug=IS_DEV)
