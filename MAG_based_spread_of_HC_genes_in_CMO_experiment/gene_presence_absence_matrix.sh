awk -F'\t' -v OFS='\t' '
  FNR==NR { genes[++n] = $1; next }
  FNR==1  { f = FILENAME; sub(/.*\//, "", f); sub(/\.tsv$/, "", f); order[++g] = f }
  { seen[f, $3] = 1 }
  END {
    printf "genome"
    for (i = 1; i <= n; i++) printf "%s%s", OFS, genes[i]
    printf "\n"
    for (j = 1; j <= g; j++) {
      printf "%s", order[j]
      for (i = 1; i <= n; i++)
        printf "%s%s", OFS, ((order[j], genes[i]) in seen ? "TRUE" : "FALSE")
      printf "\n"
    }
  }
' path/to/unique/gene/names.tsv path/to/all/gene/annotations/*.tsv > presence_absence.matrix
