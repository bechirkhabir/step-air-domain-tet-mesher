#!/usr/bin/env bash
# Installs the reference mesher into /app. It is run through the same command line and the
# same checks as any other submission. Expected result on the full suite: every case passes,
# reward 1.0 with valid = 1 and the input-integrity gate passed.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
rm -rf /app/airmesh_lib
cp -r "$here/airmesh_lib" /app/airmesh_lib
cp "$here/airmesh.py" /app/airmesh.py
chmod 755 /app/airmesh.py
chmod -R a+rX /app/airmesh_lib
