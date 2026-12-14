#!/bin/bash
# Archive the database directory into src/database/db.tar.gz.
#
# The SQLite files are not copied directly: a live database in WAL mode keeps
# recent writes in the -wal file, and a plain copy taken during a write can be
# torn. sqlite3's .backup takes a consistent snapshot (it waits for writers via
# the busy timeout) and folds the WAL in. Snapshots go to a temporary
# directory and are archived under their usual names.
set -euo pipefail

cd "$(dirname "$0")"

if ! command -v sqlite3 >/dev/null 2>&1; then
    echo "tar-db.sh: sqlite3 command not found" >&2
    exit 1
fi

snapshot_dir=$(mktemp -d)
trap 'rm -rf "$snapshot_dir"' EXIT
mkdir -p "$snapshot_dir/db"

sqlite_files=()
for name in starbase.sqlite submissions.sqlite telemetry.sqlite; do
    if [[ -f "db/$name" ]]; then
        sqlite3 "db/$name" ".timeout 30000" ".backup '$snapshot_dir/db/$name'"
        sqlite3 "$snapshot_dir/db/$name" "PRAGMA integrity_check;" | grep -qx ok \
            || { echo "tar-db.sh: integrity_check failed for $name" >&2; exit 1; }
        sqlite_files+=("db/$name")
    fi
done

tar -cf db.tar \
    db/captain/tyr/faa/blastdb \
    db/captain/tyr/faa/hmm/combined.hmm \
    db/captain/tyr/fna/hmm/combined.hmm \
    db/ships/fna/blastdb \
    -C "$snapshot_dir" "${sqlite_files[@]}"
gzip -f db.tar
echo "Wrote $(pwd)/db.tar.gz"
