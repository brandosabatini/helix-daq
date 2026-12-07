#!/usr/bin/env bash
set -euo pipefail

REPO_NAME="helix-daq"
GITHUB_OWNER="brandosabatini"
REMOTE_URL="https://github.com/${GITHUB_OWNER}/${REPO_NAME}.git"

if ! command -v gh >/dev/null 2>&1; then
  echo "GitHub CLI (gh) is required. Install it from https://cli.github.com/" >&2
  exit 1
fi

if ! gh auth status >/dev/null 2>&1; then
  gh auth login
fi

if ! git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  echo "Run this script from the root of the cloned helix-daq repository." >&2
  exit 1
fi

if ! gh repo view "${GITHUB_OWNER}/${REPO_NAME}" >/dev/null 2>&1; then
  gh repo create "${GITHUB_OWNER}/${REPO_NAME}" --public --source=. --remote=origin
fi

if ! git remote get-url origin >/dev/null 2>&1; then
  git remote add origin "${REMOTE_URL}"
fi

git push -u origin main

echo "Published ${REMOTE_URL}"
