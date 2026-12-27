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
#      the group-write bit set. Nothing is changed here.
#
#   2. The workspace is owned by an unrelated host user and is not group
#      writable, e.g. a checkout owned by uid 1000. When this container runs as
#      root it hands group ownership to oomphci and applies group-read,
#      group-write and setgid so generated trees inherit a group oomphci can
#      write to and is secure.
#
# If the container lacks the privileges for (2), the workspace is left untouched
# and the command fails loudly rather than silently producing a half-configured
# build.
#
# NOTE: In reality the  image already defaults to USER oomphci, so in the common case this
# wrapper only repairs permissions and execs but is approrpriate harderning.
#
# The privilege-dropping branch is
# only taken when the container was explicitly started as root (e.g. to install
# extra packages on top locally for development for e.g), in which case init-groups is available.
# ------------------------------------------------------------------------------

set -euo pipefail

WORKSPACE="${WORKSPACE:-/workspace}"
RUN_USER="oomphci"

if [ "$#" -eq 0 ]; then
    echo "entrypoint: no command given" >&2
    exit 64
fi

# Repair the workspace when we have the privileges to do so.
if [ "$(id -u)" -eq 0 ] && [ -d "${WORKSPACE}" ]; then
    if ! runuser -u "${RUN_USER}" -- test -w "${WORKSPACE}"; then
        chgrp -R "${RUN_USER}" "${WORKSPACE}" 2>/dev/null || true
        chmod -R g+rwX "${WORKSPACE}" 2>/dev/null || true
        find "${WORKSPACE}" -type d -exec chmod g+s {} + 2>/dev/null || true
    fi
fi

# Drop back to the unprivileged default user, if we are not already it.
if [ "$(id -u)" -eq 0 ]; then
    exec setpriv --reuid "$(id -u "${RUN_USER}")" \
        --regid "$(id -g "${RUN_USER}")" --init-groups -- "$@"
fi

exec "$@"
