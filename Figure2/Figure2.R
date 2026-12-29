# Figure 2, panels A-G.

library(ggplot2)
library(patchwork)
library(gggenes)

theme_set(theme_bw(base_size = 7) +
            theme(panel.grid.minor = element_blank(), legend.key.size = unit(2.5, "mm"),
                  legend.margin = margin(0, 0, 0, 0)))
red <- "#B2182B"
blue <- "#2166AC"
donor_colours <- c(D1 = "#E64B35", D2 = "#4DBBD5", D3 = "#00A087", D4 = "#3C5488")
set.seed(1)

# Relative abundance (%) on a log10 axis; zero is drawn at the bottom of the axis (0.0001%)
log_pct <- function(x) log10(x + 1e-4)
pct_axis <- scale_y_continuous(breaks = -4:1, labels = c("0", "0.001", "0.01", "0.1", "1", "10"),
                               limits = c(-4, 1.5))

# (A) P. acidilactici and P. pentosaceus by donor and sample type
a <- read.csv("data/Fig2A.csv")
a <- rbind(data.frame(a[c("Donor", "Type")], Species = "P. acidilactici",
                      Pct = a$P_acidilactici_pct),
           data.frame(a[c("Donor", "Type")], Species = "P. pentosaceus",
                      Pct = a$P_pentosaceus_pct))
a$Type <- factor(a$Type, levels = c("INO", "Water", "MDX", "CMM"))
a$n <- ave(a$Pct, a$Donor, a$Type, a$Species, FUN = length)
dodge <- position_dodge(0.75)
# Boxes for groups of at least four samples; smaller groups get a median line.
# geom_blank() keeps the sample types in the same order in every facet.
pA <- ggplot(a, aes(Type, log_pct(Pct), colour = Species)) +
  geom_blank() +
  geom_boxplot(data = a[a$n >= 4, ], outlier.shape = NA, position = dodge, width = 0.6,
               linewidth = 0.25) +
  stat_summary(data = a[a$n < 4, ], fun = median, fun.min = median, fun.max = median,
               geom = "crossbar", position = dodge, width = 0.5, linewidth = 0.25) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
             size = 0.25, alpha = 0.5) +
  facet_grid(. ~ Donor, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = c("P. acidilactici" = "#C0392B", "P. pentosaceus" = "#2E86C1"),
                      name = NULL) +
  pct_axis +
  labs(x = NULL, y = "Relative abundance (%)", tag = "(A)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
        legend.text = element_text(face = "italic"))

# (B) CMMs that enriched P. acidilactici in at least two of D1-D3 (outlined cells).
# Numbers: mean abundance (%) when >= 0.1%; nd: not detected; grey: not tested.
b <- read.csv("data/Fig2B.csv")
b$CMM <- factor(b$CMM, levels = rev(unique(b$CMM)))
b$Label <- ""
shown <- which(b$Mean_abundance_pct >= 0.1)
b$Label[shown] <- sprintf("%.1f", b$Mean_abundance_pct[shown])
b$Label[which(b$Mean_abundance_pct == 0 & b$log2FC == 0)] <- "nd"
pB <- ggplot(b, aes(Donor, CMM, fill = pmax(pmin(log2FC, 12), -4))) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_tile(data = b[which(b$Enriched), ], fill = NA, colour = "black", linewidth = 0.3,
            width = 0.9, height = 0.9) +
  geom_text(aes(label = Label), size = 2.1) +
  scale_fill_gradient2(low = blue, mid = "white", high = red, limits = c(-4, 12),
                       breaks = c(-4, 0, 4, 8, 12), labels = c("\u2264 -4", "0", "4", "8", "12"),
                       na.value = "grey88",
                       name = expression(log[2] * "FC")) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, tag = "(B)") +
  theme(panel.grid = element_blank())

# (C) P. acidilactici along the COF granule series (0% = MDX).
# Lines: donor means of the log values; rho: Spearman correlation with concentration.
cc <- read.csv("data/Fig2C.csv")
rho <- sapply(split(cc, cc$Donor),
              function(x) cor(x$Dose_pct, x$P_acidilactici_pct, method = "spearman"))
pC <- ggplot(cc, aes(Dose_pct, log_pct(P_acidilactici_pct), colour = Donor)) +
  geom_jitter(width = 0.12, height = 0, size = 0.6) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.45) +
  annotate("text", x = -0.3, y = 1.4, hjust = 0, size = 2.1,
           label = paste("\u03c1:", paste(names(rho), sprintf("%.2f", rho), collapse = ", "))) +
  scale_colour_manual(values = donor_colours, name = NULL) +
  scale_x_continuous(breaks = c(0, 1, 3, 5)) +
  pct_axis +
  labs(x = "COF granule (%)", y = expression(italic("P. acidilactici") * " (%)"), tag = "(C)") +
  theme(legend.position = "top")

# (D) D1: COF granules (0% = MDX) and COF water extract (COF-WE; 0% = water)
d <- read.csv("data/Fig2D.csv")
prep <- c(Granule = "COF granule", "Water extract" = "COF-WE")
pD <- ggplot(d, aes(Dose_pct, log_pct(P_acidilactici_pct), shape = Preparation,
                    linetype = Preparation)) +
  geom_jitter(width = 0.1, height = 0, size = 0.7, colour = donor_colours[["D1"]]) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.5, colour = donor_colours[["D1"]]) +
  scale_shape_manual(values = c(Granule = 16, "Water extract" = 1), labels = prep, name = NULL) +
  scale_linetype_manual(values = c(Granule = "solid", "Water extract" = "22"), labels = prep,
                        name = NULL) +
  scale_x_continuous(breaks = c(0, 1, 3, 5)) +
  pct_axis +
  labs(x = "COF (%)", y = expression(italic("P. acidilactici") * " (%)"), tag = "(D)") +
  theme(legend.position = "top", legend.key.width = unit(5, "mm"))

# (E) ddPCR of P. acidilactici in D1 (copies per ng DNA, 95% confidence interval).
# Fold change of geometric means; Welch's t test on log10 values.
# Dashed line: one positive droplet.
e <- read.csv("data/Fig2E.csv")
e$Treatment <- factor(e$Treatment, levels = c("Water", "COF 5%"))
logs <- split(log10(e$Copies_per_ng), e$Treatment)
fold <- 10^(mean(logs[["COF 5%"]]) - mean(logs[["Water"]]))
p <- t.test(logs[["COF 5%"]], logs[["Water"]])$p.value
pE <- ggplot(e, aes(Treatment, Copies_per_ng, colour = Treatment, group = Replicate)) +
  geom_hline(yintercept = median(e$One_droplet_per_ng), linetype = 2, linewidth = 0.25,
             colour = "grey60") +
  geom_pointrange(aes(ymin = CI_low, ymax = CI_high), position = position_dodge(0.45),
                  size = 0.15, linewidth = 0.3) +
  annotate("text", x = 1.5, y = 9000, size = 2.1, lineheight = 0.9,
           label = sprintf("%.0f-fold\np = %.2g", fold, p)) +
  scale_colour_manual(values = c(Water = "grey40", "COF 5%" = donor_colours[["D1"]]),
                      guide = "none") +
  scale_y_log10(breaks = c(0.1, 1, 10, 100, 1000), labels = c("0.1", "1", "10", "100", "1000"),
                limits = c(0.05, 3e4)) +
  labs(x = NULL, y = expression("ddPCR, copies ng"^-1 * " DNA"), tag = "(E)")

# (F) pdu locus of isolate J1; unnamed genes are labelled with their locus number
f <- read.csv("data/Fig2F.csv", colClasses = c(Gene = "character"))
class_colours <- c("Microcompartment shell" = "#91D1C2",
                   "B12-dependent diol dehydratase and reactivase" = "#E64B35",
                   "B12 adenosylation" = "#F39B7F",
                   "Propionaldehyde -> propanol / propionate" = "#3C5488",
                   "Other pdu-associated protein" = "grey88")
f$Class <- factor(f$Class, levels = names(class_colours))
f$Mid <- (f$Start + f$End) / 2000
named <- f[f$Gene != "", ]
named$y <- rep(c(1.3, 1.46), length.out = nrow(named))
unnamed <- f[f$Gene == "", ]
unnamed$Number <- sub("J1_00", "", unnamed$Locus)
pF <- ggplot(f, aes(xmin = Start / 1000, xmax = End / 1000, y = "J1", fill = Class,
                    forward = Strand == "+")) +
  geom_gene_arrow(arrowhead_height = unit(3.2, "mm"), arrow_body_height = unit(2.4, "mm"),
                  arrowhead_width = unit(1.2, "mm"), linewidth = 0.2) +
  geom_text(data = named, aes(Mid, y, label = Gene), inherit.aes = FALSE, size = 2.1,
            fontface = "italic") +
  geom_text(data = unnamed, aes(Mid, 0.72, label = Number), inherit.aes = FALSE, size = 2.1) +
  scale_fill_manual(values = class_colours, name = NULL) +
  labs(x = expression("Position on the " * italic("P. acidilactici") * " J1 chromosome (kb)"),
       y = NULL, tag = "(F)") +
  theme_genes() +
  theme(text = element_text(size = 7), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), legend.key.size = unit(2.5, "mm"))

# (G) Species contributions to 1,2-propanediol degradation (PWY-7013) along the COF series
g <- read.csv("data/Fig2G.csv")
species_colours <- c("Pediococcus acidilactici" = "#C0392B", "Anaerobutyricum hallii" = "#DC9F2E",
                     "Levilactobacillus brevis" = "#7E6148", "Clostridium baratii" = "#B09C85",
                     "Escherichia coli" = "#F39B7F", "Klebsiella oxytoca" = "#8491B4",
                     "Other" = "grey70", "Unclassified" = "grey90")
g$Species <- factor(g$Species, levels = names(species_colours))
species_labels <- parse(text = sprintf(c(rep("italic('%s')", 6), "'%s'", "'%s'"),
                                       names(species_colours)))
g$Dose <- factor(g$Dose_pct, levels = c(0, 1, 3, 5))
pG <- ggplot(g, aes(Dose, CPM, fill = Species)) +
  geom_col(width = 0.75) +
  facet_grid(. ~ Donor) +
  scale_fill_manual(values = species_colours, labels = species_labels, name = NULL) +
  scale_x_discrete(drop = FALSE) +
  labs(x = "COF granule (%)", y = "PWY-7013 (stratified CPM)", tag = "(G)")

row1 <- pA + pB + plot_layout(widths = c(114, 66))
row2 <- pC + pD + pE + plot_layout(widths = c(70, 70, 40))
fig <- wrap_elements(row1) / wrap_elements(row2) / wrap_elements(pF) / wrap_elements(pG) +
  plot_layout(heights = c(56, 52, 30, 50))
ggsave("Figure2.pdf", fig, width = 180, height = 195, units = "mm", device = cairo_pdf)
