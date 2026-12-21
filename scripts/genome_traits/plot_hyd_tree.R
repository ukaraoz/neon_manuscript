### Figures for step 9 ([NiFe]-hydrogenase subgroup tree).
###   input   <work_dir>/full.treefile          FastTree tree of references + NEON proteins (step 9)
###           <work_dir>/hyd_placements.tsv     per NEON protein: subgroup call (EPA-ng/gappa)
###           <work_dir>/hyd_genome_calls.tsv   per NEON genome: subgroups called
###           <refs_dir>/hyd_refs_meta.tsv      reference subgroups
###   output  <work_dir>/figures/hyd_tree.pdf/.png     circular tree, references coloured by subgroup class, subgroup
###                                                     labels at each subgroup's reference MRCA, NEON proteins in black
###           <work_dir>/figures/hyd_calls_by_lineage.pdf/.png   NEON genomes per phylum by subgroup call
### Subgroup classes (7, fixed order, dataviz reference palette): 1h, 1d, 1f, other group 1 (1a-c, 1e, 1g, 1i-k),
### 2a, other group 2 (2b-2e), group 3/4 (root). Genome class for the lineage summary, by priority:
### 1h > 2a > 1d > 1f > other group 1 > group-level only > unresolved.
### Usage: Rscript plot_hyd_tree.R <work_dir> <refs_dir>   (local; needs ape, ggtree, ggplot2, dplyr)
suppressPackageStartupMessages({ library(ape); library(ggtree); library(ggplot2); library(dplyr) })
a = commandArgs(TRUE); work = a[1]; refs = a[2]
fig = file.path(work, "figures"); dir.create(fig, showWarnings = FALSE)
rd = function(f) read.delim(f, check.names = FALSE, quote = "", colClasses = "character")
cls_lv = c("1h (atmospheric H2)", "1d (O2-tolerant)", "1f", "other group 1", "2a", "other group 2", "group 3/4 (root)")
pal = setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"), cls_lv)
cls = function(s) case_when(s == "1h" ~ cls_lv[1], s == "1d" ~ cls_lv[2], s == "1f" ~ cls_lv[3], grepl("^1", s) ~ cls_lv[4],
                            s == "2a" ~ cls_lv[5], grepl("^2", s) ~ cls_lv[6], TRUE ~ cls_lv[7])

rm_ = rd(file.path(refs, "hyd_refs_meta.tsv"))
tr = read.tree(file.path(work, "full.treefile"))
og = intersect(tr$tip.label, rm_$label[rm_$group %in% c("3", "4")])
r = tryCatch(root(tr, outgroup = og, resolve.root = TRUE), error = function(e) root(tr, og[1], resolve.root = TRUE))
tr = ladderize(r)
tips = tibble(label = tr$tip.label) %>% left_join(rm_ %>% select(label, subgroup), by = "label") %>%
  mutate(ref = !is.na(subgroup), class = ifelse(ref, cls(subgroup), "NEON MAG protein"))
p = ggtree(tr, layout = "circular", size = 0.15, colour = "#9e9e9e") %<+% tips +
  geom_tippoint(aes(subset = !ref), size = 0.35, colour = "#191919", alpha = 0.6) +
  geom_tippoint(aes(subset = ref, colour = class), size = 1.6) +
  scale_colour_manual(values = pal, breaks = cls_lv, name = "Reference subgroup")
# subgroup labels at the MRCA of each subgroup's references
for (s in sort(unique(rm_$subgroup))) {
  tl = intersect(rm_$label[rm_$subgroup == s], tr$tip.label); if (length(tl) < 2) next
  p = p + geom_cladelab(node = getMRCA(tr, tl), label = s, offset = 0.05, barsize = 0.4, fontsize = 3,
                        barcolour = pal[[cls(s)]], textcolour = "#191919", angle = "auto")
}
p = p + labs(title = sprintf("[NiFe]-hydrogenase large subunits: %d references + %d NEON proteins",
                             sum(tips$ref), sum(!tips$ref)),
             subtitle = paste("FastTree (LG) of references (Greening et al. 2016, HydDB subgroups) and NEON group 1 / 2a-d-e",
                              "hits; rooted on groups 3/4; black dots = NEON proteins; arcs = subgroup reference MRCAs")) +
  theme(legend.position = "right", plot.title = element_text(size = 11), plot.subtitle = element_text(size = 7, colour = "#666666"))
ggsave(file.path(fig, "hyd_tree.pdf"), p, width = 12, height = 11)
ggsave(file.path(fig, "hyd_tree.png"), p, width = 12, height = 11, dpi = 150)

# NEON genomes per phylum by subgroup call (priority class)
gc = rd(file.path(work, "hyd_genome_calls.tsv"))
pl = rd(file.path(work, "hyd_placements.tsv"))
grp_only = pl %>% group_by(genome) %>% summarise(g = any(grepl("subgroup unresolved", call)), .groups = "drop")
lv = c("1h", "2a", "1d", "1f", "other group 1", "group 1/2 (subgroup unresolved)", "unresolved")
gpal = setNames(c("#257de0", "#ee7fac", "#f47230", "#00b894", "#f2a600", "#9e9e9e", "#d9d9d9"), lv)
sm = gc %>% left_join(grp_only, by = "genome") %>%
  mutate(subs = strsplit(subgroups, ";"),
         class = case_when(sapply(subs, function(x) "1h" %in% x) ~ "1h", sapply(subs, function(x) "2a" %in% x) ~ "2a",
                           sapply(subs, function(x) "1d" %in% x) ~ "1d", sapply(subs, function(x) "1f" %in% x) ~ "1f",
                           sapply(subs, function(x) any(grepl("^1", x))) ~ "other group 1",
                           g %in% TRUE ~ "group 1/2 (subgroup unresolved)", TRUE ~ "unresolved"),
         class = factor(class, levels = lv),
         phylum = sub("^p__", "", sapply(strsplit(classification, ";"), `[`, 2))) %>%
  count(phylum, class) %>% group_by(phylum) %>% mutate(tot = sum(n)) %>% ungroup() %>%
  mutate(phylum = ifelse(tot < 5, "other phyla (< 5 genomes)", phylum)) %>%
  group_by(phylum, class) %>% summarise(n = sum(n), .groups = "drop") %>% group_by(phylum) %>% mutate(tot = sum(n)) %>%
  ungroup() %>% mutate(phylum = reorder(phylum, tot))
p2 = ggplot(sm, aes(x = n, y = phylum, fill = class)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = gpal, drop = FALSE, name = "Genome call\n(priority order)") +
  labs(x = "NEON genomes", y = NULL, title = "[NiFe] group 1 / 2a subgroup calls by phylum",
       subtitle = "Per genome, highest-priority subgroup placed with aLWR >= 0.7: 1h > 2a > 1d > 1f > other group 1") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.subtitle = element_text(size = 8, colour = "#666666"))
ggsave(file.path(fig, "hyd_calls_by_lineage.pdf"), p2, width = 9, height = 6)
ggsave(file.path(fig, "hyd_calls_by_lineage.png"), p2, width = 9, height = 6, dpi = 150)
message("figures in ", fig)
