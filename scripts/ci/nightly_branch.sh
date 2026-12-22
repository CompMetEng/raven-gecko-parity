#!/usr/bin/env bash
# Keeps the nightly reports on a branch of their own, because develop accepts changes only
# through pull requests.
#
#   nightly_branch.sh name <branch>              the results branch of a run on <branch>
#   nightly_branch.sh fetch <results> <dir>      check the results branch out into <dir>; an
#                                                empty folder without history if it does not exist
#   nightly_branch.sh publish <results> <dir> <message>
#                                                commit everything in <dir> and push it
#
# Runs on develop write to nightly-results. Runs on another branch write to a branch of
# their own, so a trial run does not replace the reports of develop.
set -euo pipefail

command=${1:-}
case $command in
  name)
    if [ "$2" = develop ]; then
      echo nightly-results
    else
      echo "nightly-results-$(printf '%s' "$2" | tr -c 'A-Za-z0-9._-' '-')"
    fi
    ;;
  fetch)
    branch=$2 dir=$3
    # Exit code 2 of ls-remote means that the branch does not exist; any other failure stops here.
    rc=0
    git ls-remote --exit-code origin "refs/heads/$branch" >/dev/null || rc=$?
    if [ "$rc" -eq 0 ]; then
      git fetch --quiet --depth 1 origin "refs/heads/$branch"
      git worktree add --quiet --detach "$dir" FETCH_HEAD
    elif [ "$rc" -eq 2 ]; then
      git worktree add --quiet --detach "$dir"
      git -C "$dir" checkout --quiet --orphan "local-$branch"
      git -C "$dir" rm -r --force --quiet .
    else
      echo "cannot read the branches of origin" >&2
      exit 1
    fi
    ;;
  publish)
    branch=$2 dir=$3 message=$4
    git -C "$dir" add --all
    if [ -z "$(git -C "$dir" status --porcelain)" ]; then
      echo "nothing changed"
      exit 0
    fi
    git -C "$dir" \
      -c user.name="github-actions[bot]" \
      -c user.email="41898282+github-actions[bot]@users.noreply.github.com" \
      commit --quiet -m "$message"
    # Pushed from the main checkout, which holds the credentials of the job.
    git push --quiet origin "$(git -C "$dir" rev-parse HEAD):refs/heads/$branch"
    echo "pushed to $branch"
    ;;
  *)
    echo "usage: nightly_branch.sh name|fetch|publish ..." >&2
    exit 2
    ;;
esac
