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
# Both images start this wrapper as root and run the requested command as
# oomphci. An explicit non-root --user skips the permission repair and UID change.
# ------------------------------------------------------------------------------

set -euo pipefail

WORKSPACE="${WORKSPACE:-/workspace}"
RUN_USER="oomphci"

if [ "$#" -eq 0 ]; then
    echo "entrypoint: no command given" >&2
    exit 64
fi

# A bind-mounted repository is owned by the host user, not by oomphci, so git
# refuses to touch it with "dubious ownership". Register the workspace as a safe
# directory for oomphci so the generated/untracked-file checks work; this is
# per-container state and is not baked into the image.
if [ -e "${WORKSPACE}/.git" ]; then
    if [ "$(id -u)" -eq 0 ]; then
        runuser -u "${RUN_USER}" -- git config --global --add safe.directory "${WORKSPACE}"
    elif [ "$(id -u)" -eq "$(id -u "${RUN_USER}")" ]; then
        git config --global --add safe.directory "${WORKSPACE}"
    fi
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
# HOME must be reset alongside the uid: this wrapper starts as root so it can
# repair the workspace, which leaves HOME=/root behind. Tools that write to
# $HOME (dvips writes ~/.dvipsrc, ccache uses ~/.cache/ccache) would then fail
# for oomphci, so point HOME at the user's own home directory.
if [ "$(id -u)" -eq 0 ]; then
    RUN_HOME="$(getent passwd "${RUN_USER}" | cut -d: -f6)"
    [ -n "${RUN_HOME}" ] && export HOME="${RUN_HOME}"
    exec setpriv --reuid "$(id -u "${RUN_USER}")" \
        --regid "$(id -g "${RUN_USER}")" --init-groups -- "$@"
fi

exec "$@"
