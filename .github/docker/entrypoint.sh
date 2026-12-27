#!/bin/bash
# ------------------------------------------------------------------------------
# Start-up wrapper for the oomph-lib CI and docs images.
#
# The repository is bind-mounted into the container instead of being copied into
# the image, so the ownership and directory modes of /workspace are supplied by
# the host. The default user, oomphci, is unprivileged but must still be able to
# create build/, install/ and CMakeUserPresets.json inside that tree.
#
# Two host configurations are supported:
#
#   1. The workspace is already writable by oomphci, either because it is owned
#      by oomphci or because it belongs to a group oomphci is a member of with
#      the group-write bit set. Nothing is changed.
#
#   2. The workspace is owned by an unrelated host user and is not group
#      writable, e.g. a checkout owned by uid 1000. When this container has the
#      privileges to do so, group ownership is handed to oomphci and group-read,
#      group-write and setgid are applied so generated trees inherit a group
#      oomphci can write to.
#
# If the container lacks the privileges for (2), the workspace is left untouched
# and the command fails loudly rather than silently producing a half-configured
# build.
#
# The real command is re-exec'd with "exec", so signals and exit statuses reach
# it directly and no extra process is left in front of it.
# ------------------------------------------------------------------------------

set -euo pipefail

WORKSPACE="${WORKSPACE:-/workspace}"
RUN_USER="oomphci"

if [ "$#" -eq 0 ]; then
    echo "entrypoint: no command given" >&2
    exit 64
fi

# Already usable by oomphci? If so, leave the host's ownership alone.
if [ -d "${WORKSPACE}" ] && ! runuser -u "${RUN_USER}" -- test -w "${WORKSPACE}"; then
    if [ "$(id -u)" -eq 0 ]; then
        chgrp -R "${RUN_USER}" "${WORKSPACE}" 2>/dev/null || true
        chmod -R g+rwX "${WORKSPACE}" 2>/dev/null || true
        find "${WORKSPACE}" -type d -exec chmod g+s {} + 2>/dev/null || true
    else
        echo "oomph-lib: ${WORKSPACE} is not writable by ${RUN_USER} and this" >&2
        echo "            container is not root, so it could not be repaired." >&2
    fi
fi

exec setpriv --reuid "$(id -u "${RUN_USER}")" --regid "$(id -g "${RUN_USER}")" \
    --init-groups -- "$@"
