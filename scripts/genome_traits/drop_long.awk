# Drops FASTA records longer than 100,000 residues (HMMER's per-sequence limit: hmmsearch aborts with "Target sequence
# length > 100K"). Such records are gene-calling artefacts, e.g. prodigal ORFs across long runs of Ns in an assembly
# (RS_GCF_002953255.1: 766,145 aa, mostly X). Used where steps 7, 9, 9b and 11 pool genome proteins. Reports drops on stderr.
function flush() { if (h != "") { if (n <= 100000) printf "%s%s", h, s; else { d++; printf "dropped %s (%d aa > 100,000)\n", id, n > "/dev/stderr" } } }
/^>/ { flush(); id = substr($1, 2); h = $0 "\n"; s = ""; n = 0; next }
{ s = s $0 "\n"; n += length($0) }
END { flush() }
