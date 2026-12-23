#!/usr/bin/env bash
# Prints the revision of the other repository to compare a pull request with: the branch
# with the name of the pull request's branch when that repository has one, else the given ref.
#
#   matching_branch.sh <repository URL> <ref> <branch of the pull request, or empty>
#
# Only a ref of develop is replaced, and main and develop are no branches of a change.
set -euo pipefail

url=$1 ref=$2 branch=$3
if [ "$ref" = develop ] && [ -n "$branch" ] && [ "$branch" != develop ] && [ "$branch" != main ]; then
  # --exit-code gives 2 when no branch matches; another status is a failed request.
  status=0
  git ls-remote --exit-code "$url" "refs/heads/$branch" > /dev/null || status=$?
  case $status in
    0) ref=$branch
       echo "::notice::compared with the branch $branch of $url" >&2 ;;
    2) ;;
    *) exit "$status" ;;
  esac
fi
echo "$ref"
