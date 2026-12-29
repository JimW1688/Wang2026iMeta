# Figure 1, panels B-H.

library(ggplot2)
library(patchwork)

theme_set(theme_bw(base_size = 7) +
            theme(panel.grid.minor = element_blank(), legend.key.size = unit(2.5, "mm"),
                  legend.margin = margin(0, 0, 0, 0)))
red <- "#B2182B"
blue <- "#2166AC"
mfh_colours <- c(MFH = "#00A087", "non-MFH" = "#E64B35")
set.seed(1)

# (B) Genera changed by maltodextrin (MDX) relative to water
b <- read.csv("data/Fig1B.csv")
pB <- ggplot(b, aes(log2FC, reorder(Genus, log2FC), fill = log2FC > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("TRUE" = red, "FALSE" = blue), guide = "none") +
  labs(x = expression(log[2] * "FC (MDX/water)"), y = NULL, tag = "(B)") +
  theme(axis.text.y = element_text(face = "italic"))

# (C) NMF community signatures in the control samples
c1 <- read.csv("data/Fig1C.csv")
c1$Control <- factor(c1$Control, levels = c("MDX", "Water", "INO"))
signature_names <- c(NS1 = "NS1 Anaerostipes", NS2 = "NS2 Ligilactobacillus",
                     NS3 = "NS3 Faecalibacterium", NS4 = "NS4 Escherichia",
                     NS5 = "NS5 Bifidobacterium")
pC <- ggplot(c1, aes(Mean_weight, Control, fill = Signature)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
  facet_grid(Donor ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("#7E6148", "#F2B701", "#8491B4", "#B09C85", "#91D1C2"),
                    labels = signature_names, name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0%", "50%", "100%"),
                     expand = c(0, 0)) +
  labs(x = "Mean signature weight", y = NULL, tag = "(C)") +
  guides(fill = guide_legend(ncol = 1)) +
  theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

# (D) Cross-donor response classes (vs water); asterisk: MDX alone changed the genus
# in the same direction
d <- read.csv("data/Fig1D.csv")
d$Label <- paste0(d$Genus, ifelse(d$MDX_same_direction, " *", ""))
d$Label <- factor(d$Label, levels = rev(unique(d$Label)))
d$Class <- factor(d$Class,
                  levels = c("Consistent up", "Consistent down", "Donor-specific", "Mixed"))
pD <- ggplot(d, aes(n_CMMs, Label, fill = Class)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c("Consistent up" = red, "Consistent down" = blue,
                               "Donor-specific" = "#F4A582", Mixed = "grey80"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "No. of CMMs (vs water, D1\u2013D4)", y = NULL, tag = "(D)") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom")

# (E) PERMANOVA: variance explained by CMM, donor, and their interaction (C x D)
e <- read.csv("data/Fig1E.csv")
e$Term <- factor(e$Term, levels = c("Residual", "Interaction", "Donor", "CMM"))
short <- c(CMM = "CMM", Donor = "Donor", Interaction = "C \u00d7 D")
e$Label <- ifelse(e$Term == "Residual", "",
                  sprintf("%s\n%.1f%%", short[as.character(e$Term)], 100 * e$R2))
pE <- ggplot(e, aes(Profile, 100 * R2, fill = Term)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = Label, colour = Term %in% c("CMM", "Donor")),
            position = position_stack(vjust = 0.5), size = 2.1, lineheight = 0.9) +
  scale_fill_manual(values = c(CMM = "#E64B35", Donor = "#4DBBD5", Interaction = "#F39B7F",
                               Residual = "grey85"), guide = "none") +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey10"), guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = NULL, y = expression("PERMANOVA R"^2 * " (%)"), tag = "(E)")

# (F) CMM effects on genera (vs MDX); dots: concordant changes; top bar: MFH status.
# The rows of Fig1F.csv are in the plotted order (CMMs left to right, genera top to bottom).
f <- read.csv("data/Fig1F.csv")
f$CMM <- factor(f$CMM, levels = unique(f$CMM))
f$Genus <- factor(f$Genus, levels = rev(unique(f$Genus)))
pF_bar <- ggplot(unique(f[c("CMM", "MFH")]), aes(CMM, 1, fill = MFH)) +
  geom_tile() +
  scale_fill_manual(values = mfh_colours, name = NULL) +
  labs(tag = "(F)") +
  theme_void(base_size = 7)
pF_map <- ggplot(f, aes(CMM, Genus, fill = pmax(pmin(log2FC, 6), -6))) +
  geom_tile() +
  geom_point(data = f[f$Concordant, ], size = 0.15) +
  scale_fill_gradient2(low = blue, mid = "white", high = red, limits = c(-6, 6),
                       breaks = c(-6, -3, 0, 3, 6),
                       labels = c("\u2264 -6", "-3", "0", "3", "\u2265 6"),
                       name = expression(log[2] * "FC"),
                       guide = guide_colourbar(barwidth = unit(28, "mm"),
                                               barheight = unit(2, "mm"))) +
  scale_y_discrete(labels = function(x) ifelse(x == "Bradyrhizobium", paste(x, "\u2020"), x)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(face = "italic"), panel.grid = element_blank())
pF <- pF_bar / pF_map + plot_layout(heights = c(0.05, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.key.size = unit(2.5, "mm"))

# (G) Number of treatments with a concordant increase or decrease of each genus
g <- read.csv("data/Fig1G.csv")
g$Genus <- factor(g$Genus, levels = rev(g$Genus))
pG <- ggplot(g) +
  geom_col(aes(Increased, Genus, fill = "Up"), width = 0.7) +
  geom_col(aes(-Decreased, Genus, fill = "Down"), width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c(Up = red, Down = blue), breaks = c("Up", "Down"), name = NULL) +
  scale_x_continuous(labels = abs) +
  scale_y_discrete(labels = function(x) ifelse(x == "Bradyrhizobium", paste(x, "\u2020"), x)) +
  labs(x = "No. of treatments (vs MDX)", y = NULL, tag = "(G)") +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top")

# (H) LAB score of MFH and non-MFH CMMs by donor; Wilcoxon rank-sum test
# (not tested in D4, which has MFH CMMs only)
h <- read.csv("data/Fig1H.csv")
h$Panel <- paste0(h$Donor, " (vs ", h$Reference, ")")
p <- sapply(split(h, h$Panel), function(x) {
  if (length(unique(x$MFH)) == 2) wilcox.test(LAB_score ~ MFH, data = x)$p.value else NA
})
p_label <- data.frame(Panel = names(p),
                      label = ifelse(is.na(p), "n.a.", paste("p =", signif(p, 2))))
pH <- ggplot(h, aes(MFH, LAB_score, colour = MFH)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.3) +
  geom_jitter(width = 0.15, height = 0, size = 0.4, alpha = 0.7) +
  geom_text(data = p_label, aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE,
            vjust = 1.8, size = 2.3) +
  facet_grid(. ~ Panel) +
  scale_colour_manual(values = mfh_colours, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = NULL, y = expression("LAB score (log"[2] * ")"), tag = "(H)") +
  theme(legend.position = "top")

row1 <- pB + pC + pD + pE + plot_layout(widths = c(36, 42, 62, 40))
row3 <- pG + pH + plot_layout(widths = c(54, 126))
fig <- wrap_elements(row1) / wrap_elements(pF) / wrap_elements(row3) +
  plot_layout(heights = c(70, 72, 52))
ggsave("Figure1_B-H.pdf", fig, width = 180, height = 200, units = "mm", device = cairo_pdf)
