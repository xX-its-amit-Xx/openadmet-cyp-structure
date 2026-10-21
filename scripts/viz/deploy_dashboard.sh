#!/usr/bin/env bash
# Deploy the dashboard (OpenADMET-cyp-challenge/site) to Cloudflare (Workers static assets, the current form of Pages).
# Vercel was dropped on cost grounds (2026-10-21). Live: https://openadmet-cyp-dashboard.ashenoy000.workers.dev
# Run from ANY directory; it copies the site to a temp dir and deploys from an EMPTY working dir, because wrangler
# picks up a wrangler.jsonc in the cwd (a stray C:/Temp/wrangler.jsonc once deployed an unrelated folder).
set -euo pipefail
SITE="${1:-/d/Users/ashenoy00000/.windsurf/OpenADMET-cyp-challenge/site}"
TMP="$(mktemp -d)"; WORK="$(mktemp -d)"
cp -r "$SITE"/. "$TMP"/; rm -rf "$TMP/.vercel" "$TMP/vercel.json" "$TMP"/*.bak
cd "$WORK"
npx wrangler deploy --name openadmet-cyp-dashboard --assets "$TMP" --compatibility-date 2026-10-01
