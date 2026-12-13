#!/bin/bash
# One-time Dropbox link for sim1 archiving (rclone remote "sim1box", Dropbox "App folder" app).
# Run it yourself in sim1's terminal:  bash ~/bin/dropbox_setup.sh
# Key, secret and code are read from the keyboard only: never echoed, logged, or kept in shell history.
# DRYRUN=1 bash ~/bin/dropbox_setup.sh  -> uses fake values, builds the token JSON, contacts nothing.
set -euo pipefail
set +o history 2>/dev/null || true
umask 077
REMOTE=sim1box
RC=${RCLONE:-$HOME/.local/bin/rclone}
PY=/usr/bin/python3

build_json() { # reads the Dropbox /oauth2/token response on stdin -> rclone token JSON on stdout
  "$PY" -I -c '
import json, sys, datetime as dt
r = json.load(sys.stdin)
if "access_token" not in r or "refresh_token" not in r:
    sys.exit("token exchange failed: " + str(r.get("error_description") or r.get("error") or "no access/refresh token"))
exp = dt.datetime.now(dt.timezone.utc) + dt.timedelta(seconds=int(r.get("expires_in", 14400)))
print(json.dumps({"access_token": r["access_token"], "token_type": "bearer",
                  "refresh_token": r["refresh_token"], "expiry": exp.isoformat(timespec="seconds")}))'
}

if [ "${DRYRUN:-0}" = 1 ]; then
  echo '{"access_token":"FAKE_AT","token_type":"bearer","expires_in":14400,"refresh_token":"FAKE_RT","account_id":"x"}' | build_json
  echo '{"error":"invalid_grant","error_description":"code has expired"}' | build_json || echo "(error path ok)"
  exit 0
fi

[ -x "$RC" ] || { echo "rclone not found at $RC (install it first)"; exit 1; }
if "$RC" listremotes 2>/dev/null | grep -qx "$REMOTE:"; then
  echo "remote $REMOTE already exists; remove it first with: $RC config delete $REMOTE"; exit 1; fi

read -r -p "Dropbox App key: " KEY
read -r -s -p "Dropbox App secret (hidden): " SECRET; echo
[ -n "$KEY" ] && [ -n "$SECRET" ] || { echo "key and secret are required"; exit 1; }
echo
echo "Open this link on your phone, log in, tap Allow, and copy the code Dropbox shows:"
echo "  https://www.dropbox.com/oauth2/authorize?client_id=${KEY}&response_type=code&token_access_type=offline"
echo
read -r -s -p "Paste the code here (hidden): " CODE; echo
[ -n "$CODE" ] || { echo "no code given"; exit 1; }

# secrets go to curl through a here-doc config on stdin, so they never appear in the process list
RESP=$(curl -sS -K - https://api.dropboxapi.com/oauth2/token <<EOF
data-urlencode = "grant_type=authorization_code"
data-urlencode = "code=${CODE}"
data-urlencode = "client_id=${KEY}"
data-urlencode = "client_secret=${SECRET}"
EOF
) || { echo "could not reach Dropbox"; exit 1; }
unset CODE
TOKEN=$(printf '%s' "$RESP" | build_json) || exit 1
unset RESP

"$RC" config create "$REMOTE" dropbox client_id "$KEY" client_secret "$SECRET" token "$TOKEN" --non-interactive >/dev/null
unset SECRET TOKEN
chmod 600 "$HOME/.config/rclone/rclone.conf"

echo "Testing the link..."
if "$RC" lsd "$REMOTE:" >/dev/null 2>/tmp/sim1box_test.$$ && "$RC" about "$REMOTE:"; then
  echo "OK: remote $REMOTE works (App folder = Apps/<your app name>/ in your Dropbox)"
else
  echo "ERROR: $(head -3 /tmp/sim1box_test.$$)"
fi
rm -f /tmp/sim1box_test.$$
