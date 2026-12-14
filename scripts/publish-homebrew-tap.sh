#!/usr/bin/env bash
# Download the cargo-dist-generated `samx.rb` formula from a GitHub Release,
# validate its Ruby syntax, and publish it to `ravishar313/homebrew-samx`.
#
# Usage:
#   scripts/publish-homebrew-tap.sh <tag> [--dry-run]
#
# Examples:
#   scripts/publish-homebrew-tap.sh v0.1.0 --dry-run
#   scripts/publish-homebrew-tap.sh v0.1.0
set -euo pipefail

UPSTREAM_REPO="ravishar313/samx"
TAP_REPO="ravishar313/homebrew-samx"
FORMULA_NAME="samx.rb"

usage() {
  cat <<'EOF'
Usage: scripts/publish-homebrew-tap.sh <tag> [--dry-run]

Arguments:
  <tag>       GitHub Release tag in ravishar313/samx (e.g. v0.1.0)

Options:
  --dry-run   Download, validate, and show the git diff without committing or pushing
  -h, --help  Show this help message
EOF
}

TAG=""
DRY_RUN=0

while (($# > 0)); do
  case "$1" in
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    -*)
      echo "error: unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
    *)
      if [[ -n "$TAG" ]]; then
        echo "error: unexpected argument: $1" >&2
        usage >&2
        exit 2
      fi
      TAG="$1"
      shift
      ;;
  esac
done

if [[ -z "$TAG" ]]; then
  echo "error: missing required <tag> argument" >&2
  usage >&2
  exit 2
fi

for cmd in gh ruby git; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "error: required command not found in PATH: $cmd" >&2
    exit 1
  fi
done

TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

FORMULA_DL="${TMPDIR_WORK}/${FORMULA_NAME}"
TAP_DIR="${TMPDIR_WORK}/homebrew-samx"

echo "Downloading ${FORMULA_NAME} from ${UPSTREAM_REPO} (${TAG})..."
gh release download "$TAG" \
  -R "$UPSTREAM_REPO" \
  -p "$FORMULA_NAME" \
  -D "$TMPDIR_WORK"

if [[ ! -f "$FORMULA_DL" ]]; then
  echo "error: ${FORMULA_NAME} was not downloaded from release ${TAG}" >&2
  exit 1
fi

echo "Validating Ruby syntax for ${FORMULA_NAME}..."
ruby -c "$FORMULA_DL"

echo "Cloning ${TAP_REPO}..."
gh repo clone "$TAP_REPO" "$TAP_DIR"

mkdir -p "${TAP_DIR}/Formula"
cp "$FORMULA_DL" "${TAP_DIR}/Formula/${FORMULA_NAME}"

git -C "$TAP_DIR" add "Formula/${FORMULA_NAME}"

if git -C "$TAP_DIR" diff --cached --quiet; then
  echo "Formula/${FORMULA_NAME} is already up to date for ${TAG}; nothing to commit."
  exit 0
fi

echo "Changes to ${TAP_REPO}:"
git -C "$TAP_DIR" diff --cached

if ((DRY_RUN)); then
  echo "--dry-run enabled: skipping commit and push."
  exit 0
fi

VERSION="${TAG#v}"
git -C "$TAP_DIR" commit -m "samx ${VERSION}"
git -C "$TAP_DIR" push

echo "Published Formula/${FORMULA_NAME} (${TAG}) to ${TAP_REPO}."
