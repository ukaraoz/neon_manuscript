### Figures for step 11 (DsrAB type tree).
###   input   <work_dir>/<A|B>/full.treefile     FastTree tree of references + NEON proteins, per subunit (DsrA, DsrB)
###           <work_dir>/dsr_placements.tsv      per NEON protein: type call (EPA-ng/gappa)
###           <work_dir>/dsr_genome_calls.tsv    per NEON genome: oxidative / reductive / mixed / unresolved
###           <refs_dir>/dsr_refs_meta.tsv       reference type and lineage
###   output  <work_dir>/figures/dsr_tree_<A|B>.pdf/.png   rooted on the reductive archaeal type; references coloured by
###                                                         type, NEON proteins as black triangles labelled with lineage,
###                                                         genome and protein call; node dots: SH-like support >= 0.9
###           <work_dir>/figures/dsr_calls_by_lineage.pdf/.png   NEON genome calls per phylum/order
### Usage: Rscript plot_dsr_tree.R <work_dir> <refs_dir>   (local; needs ape, ggtree, ggplot2, dplyr)
suppressPackageStartupMessages({ library(ape); library(ggtree); library(ggplot2); library(dplyr) })
a = commandArgs(TRUE); work = a[1]; refs = a[2]
fig = file.path(work, "figures"); dir.create(fig, showWarnings = FALSE)
rd = function(f) read.delim(f, check.names = FALSE, quote = "", colClasses = "character")
types = c(oxidative = "oxidative (reverse Dsr)", reductive = "reductive bacterial type",
          reductive_archaeal = "reductive archaeal type (root)")
pal = c(setNames(c("#f47230", "#257de0", "#6a4ce2"), types), "NEON MAG protein" = "#191919")
rm_ = rd(file.path(refs, "dsr_refs_meta.tsv"))
pl = rd(file.path(work, "dsr_placements.tsv"))
lin = function(cl) { if (!nzchar(cl)) return("(lineage n/a)"); p = strsplit(cl, ";")[[1]]; paste(sub("^p__", "", p[2]), sub("^o__", "", p[4]), sub("^f__", "", p[5]), sep = "/") }

for (s in c("A", "B")) {
  f = file.path(work, s, "full.treefile"); if (!file.exists(f)) next
  tr = read.tree(f)
  og = intersect(tr$tip.label, rm_$label[rm_$type == "reductive_archaeal"])
  if (length(og)) tr = tryCatch(root(tr, outgroup = og, resolve.root = TRUE), error = function(e) root(tr, og[1], resolve.root = TRUE))
  tr = ladderize(tr)
  tips = tibble(label = tr$tip.label) %>%
    left_join(rm_ %>% select(label, type, lineage, organism), by = "label") %>%
    left_join(pl %>% select(label, genome, classification, call, type_aLWR), by = "label") %>%
    mutate(neon = startsWith(label, "Q__"), genome = ifelse(neon & is.na(genome), sub("^Q__(.*)__.*$", "\\1", label), genome),
           classification = ifelse(is.na(classification), "", classification), call = ifelse(neon & is.na(call), "not placed", call),
           type_aLWR = ifelse(is.na(type_aLWR), "", type_aLWR), cat = ifelse(neon, "NEON MAG protein", unname(types[type])),
           org = ifelse(nchar(organism) > 40, paste0(substr(organism, 1, 38), "..."), organism),
           text = ifelse(neon, sprintf("NEON %s  %s  [%s %s]", sapply(classification, lin), genome, call, type_aLWR),
                         sprintf("%s  %s", lineage, org)))
  p = ggtree(tr, size = 0.3, colour = "#666666") %<+% tips +
    geom_nodepoint(aes(subset = !isTip & suppressWarnings(as.numeric(label)) >= 0.9), size = 0.8, colour = "#191919") +
    geom_tippoint(aes(colour = cat, shape = neon), size = 2) +
    geom_tiplab(aes(label = text, fontface = ifelse(neon, "bold", "plain")), size = 2.1, offset = 0.02, colour = "#191919") +
    scale_colour_manual(values = pal, breaks = names(pal), name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    labs(title = sprintf("Dsr%s: %d references + %d NEON proteins", s, sum(!tips$neon), sum(tips$neon)),
         subtitle = paste("FastTree of references (Muller et al. 2015; Diao et al. 2023) and NEON proteins, rooted on the",
                          "reductive archaeal type; NEON labels: phylum/order/family, genome, [EPA-ng type call, aLWR]")) +
    theme(legend.position = "top", plot.title = element_text(size = 11), plot.subtitle = element_text(size = 8, colour = "#666666")) +
    xlim(0, max(node.depth.edgelength(tr)) * 2)
  h = max(7, nrow(tips) * 0.13)
  ggsave(file.path(fig, sprintf("dsr_tree_%s.pdf", s)), p, width = 12, height = h, limitsize = FALSE)
  ggsave(file.path(fig, sprintf("dsr_tree_%s.png", s)), p, width = 12, height = h, dpi = 150, limitsize = FALSE)
}

gc = rd(file.path(work, "dsr_genome_calls.tsv"))
lv = c("oxidative", "reductive", "mixed", "unresolved")
gpal = setNames(c("#f47230", "#257de0", "#ee7fac", "#bdbdbd"), lv)
sm = gc %>% mutate(lineage = sapply(classification, function(x) { p = strsplit(x, ";")[[1]]
                                      paste(sub("^p__", "", p[2]), sub("^o__", "", p[4]), sep = " / ") }),
                   call = factor(call, levels = lv)) %>%
  count(lineage, call) %>% group_by(lineage) %>% mutate(tot = sum(n)) %>% ungroup() %>% mutate(lineage = reorder(lineage, tot))
p2 = ggplot(sm, aes(x = n, y = lineage, fill = call)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 2.6, colour = "#191919") +
  scale_fill_manual(values = gpal, drop = FALSE, name = "DsrAB type") +
  labs(x = "NEON genomes", y = NULL, title = "DsrAB type calls by lineage (phylum / order)",
       subtitle = "Per genome: DsrA placement if any (else DsrB), type with aLWR >= 0.7; mixed = both types confidently placed") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), legend.position = "top",
        plot.subtitle = element_text(size = 8, colour = "#666666"))
ggsave(file.path(fig, "dsr_calls_by_lineage.pdf"), p2, width = 9, height = 6.5)
ggsave(file.path(fig, "dsr_calls_by_lineage.png"), p2, width = 9, height = 6.5, dpi = 150)
message("figures in ", fig)
