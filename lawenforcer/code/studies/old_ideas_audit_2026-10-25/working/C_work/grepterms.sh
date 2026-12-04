#!/bin/bash
# usage: grepterms.sh termsfile outfile
# each line of termsfile: label|regex
REPO="<repo>"
cd "$REPO" || exit 1
out="$2"
: > "$out"
while IFS='|' read -r label rx; do
  [ -z "$label" ] && continue
  files=$(git grep -i -l -E -e "$rx" -- '*.md' '*.tex' '*.txt' 2>/dev/null)
  n=$(printf "%s" "$files" | grep -c . )
  echo "=== $label  [$rx]  files=$n" >> "$out"
  # prefer non-archive files first
  printf "%s\n" "$files" | grep -v '^archive/' | grep -v '^canon/' | head -25 >> "$out"
  na=$(printf "%s\n" "$files" | grep -c -E '^(archive|canon)/')
  echo "   (+ $na in archive/ or canon/)" >> "$out"
done < "$1"
