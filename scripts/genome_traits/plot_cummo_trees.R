### Figures for step 7 (CuMMO trees): one annotated tree per subunit (A, B, C) and a summary of the tree calls.
###   input   <work_dir>/<A|B|C>/full.treefile   IQ-TREE tree of references + NEON queries (UFBoot support)
###           <work_dir>/cummo_genome_calls.tsv  per genome: placements per subunit and call
###           <work_dir>/query_meta.tsv          NEON query proteins (label, genome, role, classification)
###           <refs_dir>/cummo_refs_meta.tsv     reference proteins (label, group, clade, organism)
###   output  <work_dir>/figures/cummo_tree_<A|B|C>.pdf/.png, cummo_tree_calls.pdf/.png
### Trees are rooted on the archaeal AmoA references (OUTGROUP); groups use the dataviz reference palette in fixed order. Reference tips are coloured by group; NEON proteins
### are black triangles labelled with their lineage, genome and the genome's tree call. Filled node dots: UFBoot >= 95.
### Usage: Rscript plot_cummo_trees.R <work_dir> <refs_dir>   (local; needs ape, ggtree, ggplot2, dplyr)
suppressPackageStartupMessages({ library(ape); library(ggtree); library(ggplot2); library(dplyr) })
a = commandArgs(TRUE)
work = a[1]; refs = a[2]; fig = file.path(work, "figures"); dir.create(fig, showWarnings = FALSE)
rd = function(f) read.delim(f, check.names = FALSE, quote = "", colClasses = "character")

# reference groups: fixed categorical order (dataviz reference palette, slots 1-7); NEON queries in black
groups = c(PMO = "PMO (methane)", AMO = "AMO (ammonia)", HMO = "HMO (short alkanes)", OTHER = "OTHER (xmo)",
           UNKNOWN = "UNKNOWN (substrate unknown)", CONTEXT = "CONTEXT (Binatota, mixed)",
           OUTGROUP = "OUTGROUP (archaeal AMO)", PXMO = "pXMO (methanotroph pxmABC)")
pal = c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
names(pal) = groups; pal = c(pal, "NEON MAG protein" = "#191919")

# NEON lineages named in the curation (first match wins), else order/family
lineages = c("o__Nitrososphaerales" = "Nitrososphaerales", "o__Nitrospirales" = "Nitrospirales (comammox)",
             "g__Methylocystis" = "Methylocystis", "g__Methylocella" = "Methylocella", "o__JACCXJ01" = "USCgamma JACCXJ01",
             "o__Rokubacteriales" = "Rokubacteriales", "o__JACPRU01" = "JACPRU01 (Desulfobacterota_B)",
             "o__Binatales" = "Binatales", "o__Bin18" = "Bin18 (Desulfobacterota_B)", "f__SHXO01" = "SHXO01",
             "f__Stellaceae" = "Stellaceae", "p__Chloroflexota" = "Chloroflexota", "p__Actinomycetota" = "Actinomycetota")
lineage = function(cl) sapply(cl, function(x) {
  hit = names(lineages)[sapply(names(lineages), grepl, x, fixed = TRUE)]
  if (length(hit)) lineages[[hit[1]]] else sub(".*o__([^;]*);f__([^;]*).*", "\\1/\\2", x)
}, USE.NAMES = FALSE)

calls = rd(file.path(work, "cummo_genome_calls.tsv"))
qm = rd(file.path(work, "query_meta.tsv")) %>%
  left_join(calls %>% select(genome, call), by = "genome") %>%
  mutate(lin = lineage(classification), call = ifelse(is.na(call) | call == "", "no call", call))
rm_ = rd(file.path(refs, "cummo_refs_meta.tsv"))

plot_subunit = function(s) {
  tr = read.tree(file.path(work, s, "full.treefile"))
  # outgroup: archaeal AmoA references plus the NEON archaeal (Nitrososphaerales) proteins nested among them;
  # fall back to the references only, then to the first reference, if the set is not monophyletic
  og_ref = tr$tip.label[tr$tip.label %in% rm_$label[rm_$group == "OUTGROUP"]]
  og_all = c(og_ref, tr$tip.label[tr$tip.label %in% qm$label[qm$lin == "Nitrososphaerales"]])
  for (og in list(og_all, og_ref, og_ref[1])) {
    r = tryCatch(root(tr, outgroup = og, resolve.root = TRUE), error = function(e) NULL)
    if (!is.null(r)) { tr = r; message("subunit ", s, ": rooted on ", length(og), " outgroup tips"); break }
  }
  tr = ladderize(tr)
  tips = tibble(label = tr$tip.label) %>%
    left_join(rm_ %>% select(label, group, clade, organism), by = "label") %>%
    left_join(qm %>% select(label, genome, lin, call), by = "label") %>%
    mutate(neon = !is.na(genome),
           cat = ifelse(neon, "NEON MAG protein", unname(groups[group])),
           org = sub("^s__", "", organism), org = ifelse(nchar(org) > 38, paste0(substr(org, 1, 36), "..."), org),
           text = ifelse(neon, sprintf("NEON %s  %s  [%s]", lin, genome, call), sprintf("%s  %s", clade, org)))
  n = nrow(tips)
  p = ggtree(tr, linewidth = 0.3, colour = "#666666") %<+% tips +
    geom_nodepoint(aes(subset = !isTip & suppressWarnings(as.numeric(label)) >= 95), size = 0.9, colour = "#191919") +
    geom_tippoint(aes(colour = cat, shape = neon), size = 2.2) +
    geom_tiplab(aes(label = text, fontface = ifelse(neon, "bold", "plain")), size = 2.1, offset = 0.02,
                colour = "#191919") +
    scale_colour_manual(values = pal, breaks = names(pal), name = NULL, drop = FALSE) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    guides(colour = guide_legend(override.aes = list(shape = c(rep(16, length(groups)), 17), size = 3))) +
    labs(title = sprintf("CuMMO subunit %s: %d references + %d NEON proteins", s, sum(!tips$neon), sum(tips$neon)),
         subtitle = paste("IQ-TREE ML tree, rooted on archaeal AmoA; dots on nodes: UFBoot >= 95;",
                          "NEON labels: lineage, genome, tree call (all subunits)")) +
    theme(legend.position = "top", legend.text = element_text(size = 8), plot.title = element_text(size = 11),
          plot.subtitle = element_text(size = 8, colour = "#666666")) +
    xlim(0, max(node.depth.edgelength(tr)) * 1.9)
  h = max(8, n * 0.11)
  ggsave(file.path(fig, sprintf("cummo_tree_%s.pdf", s)), p, width = 12, height = h, limitsize = FALSE)
  ggsave(file.path(fig, sprintf("cummo_tree_%s.png", s)), p, width = 12, height = h, dpi = 150, limitsize = FALSE)
  message("subunit ", s, ": ", n, " tips")
}
for (s in c("A", "B", "C")) plot_subunit(s)

# summary: tree calls per NEON lineage (targets and controls)
call_lv = c("AMO", "PMO", "neither", "pXMO only", "unresolved")
call_pal = c(AMO = "#f47230", PMO = "#257de0", neither = "#00b894", `pXMO only` = "#ec4647", unresolved = "#bdbdbd")
sm = calls %>% mutate(lin = lineage(classification), role = ifelse(role == "target", "tree target", "control (already called)"),
                      call = factor(call, levels = call_lv)) %>%
  count(role, lin, call) %>% group_by(lin) %>% mutate(tot = sum(n)) %>% ungroup() %>%
  mutate(lin = reorder(lin, tot))
p = ggplot(sm, aes(x = n, y = lin, fill = call)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.5) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 2.8, colour = "#191919") +
  facet_grid(role ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = call_pal, drop = FALSE, name = "Tree call") +
  labs(x = "NEON genomes", y = NULL, title = "CuMMO tree calls by lineage",
       subtitle = "Call from the deepest subunit placed (A > B > C) with aLWR >= 0.7 at group level; else unresolved") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), legend.position = "top",
        plot.subtitle = element_text(size = 8, colour = "#666666"), strip.text.y = element_text(angle = 0))
ggsave(file.path(fig, "cummo_tree_calls.pdf"), p, width = 8, height = 5.5)
ggsave(file.path(fig, "cummo_tree_calls.png"), p, width = 8, height = 5.5, dpi = 150)
message("figures in ", fig)
