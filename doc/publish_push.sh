#!/bin/sh
# Assemble the site in a clone of the gh-pages branch and push it; when the
# push is rejected because another run has pushed first, start again from
# the new state of the branch.  Used by .github/workflows/docs-publish.yml.
#
#   publish_push.sh CLONE MESSAGE --html HTML --version V [--pdf-en F --pdf-ja F]
#
# CLONE is a clone whose remote "origin" has the branch (gh-pages, or
# $KOMEGA_PAGES_BRANCH).  EVERYTHING in its work tree is reset to the state
# of the remote branch at the start of every attempt.  The arguments after
# MESSAGE go to "publish_site.py update".
#
# The push is never forced: a run adds one commit on top of what is there.
# Because publish_site.py takes the list of the versions from the
# directories of the tree it finds and replaces only its own version,
# assembling again on the new state gives the same site as if the runs had
# happened one after the other.
#
# KOMEGA_PUBLISH_TRIES (5): attempts.  KOMEGA_PUBLISH_WAIT (10): seconds
# between them, multiplied by the number of the attempt.
set -eu
[ $# -ge 3 ] || { sed -n '2,8p' "$0"; exit 2; }
clone=$1; message=$2; shift 2
here=$(cd "$(dirname "$0")" && pwd)
branch=${KOMEGA_PAGES_BRANCH:-gh-pages}
tries=${KOMEGA_PUBLISH_TRIES:-5}
wait=${KOMEGA_PUBLISH_WAIT:-10}
python=${PYTHON:-python3}

attempt=1
while :; do
  git -C "$clone" fetch -q origin "$branch"
  git -C "$clone" reset -q --hard FETCH_HEAD
  git -C "$clone" clean -q -fdx
  "$python" "$here/publish_site.py" update --site "$clone" "$@"
  "$python" "$here/publish_site.py" check "$clone"
  git -C "$clone" add -A
  if git -C "$clone" diff --cached --quiet; then
    echo "publish_push: nothing to commit, the site is unchanged"
    exit 0
  fi
  git -C "$clone" -c user.name="github-actions[bot]" \
      -c user.email="41898282+github-actions[bot]@users.noreply.github.com" \
      commit -q -m "$message"
  if git -C "$clone" push -q origin "HEAD:refs/heads/$branch"; then
    echo "publish_push: pushed \"$message\" (attempt $attempt)"
    exit 0
  fi
  if [ "$attempt" -ge "$tries" ]; then
    echo "publish_push: the push was rejected $attempt times, giving up" >&2
    exit 1
  fi
  echo "publish_push: the push was rejected (attempt $attempt of $tries); assembling again on the new state of $branch"
  sleep $((wait * attempt))
  attempt=$((attempt + 1))
done
