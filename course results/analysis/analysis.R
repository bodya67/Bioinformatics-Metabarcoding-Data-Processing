library("phyloseq")
library('dplyr')
library('ggplot2')
library('gridExtra')
library('ape')
library('vegan')
library('FSA')
library('plyr')
library('dunn.test')
library('ggsci')
library('EcolUtils')
library('cluster')
library(zoo)
library(ampvis2)
library("viridis") 
library(ggpmisc)
library(MASS)
library(ggcorrplot)
library(ggvenn)
library(VennDiagram)
library(ggpubr)
library(MuMIn)
library(MASS)

### создать папку для результатов 
dir.create('finish_vis/',showWarnings = F, recursive = T)

### загрузить маппинг файл
mapping_file <- read.table('mapping.tsv', sep = '\t', dec = ',', quote = "", header = T)

### удалить контроль
mapping_file <- mapping_file[-c(139,140),]

### загрузить основной датафрейм 
full_table <- read.table('full_table.tsv', sep = '\t', header = T,comment.char	= '')
rownames(full_table) <- full_table$Row.names

### удалить риды по ASV по отрицательному контролю 
full_table <- subset(full_table, full_table$NC == 0)

### сдвигаем названия
full_table$Kingdom[full_table$Domain == 'k:Eukaryota'] <- 'k:Eukaryota'

### Удаляем ненужное 
full_table <- subset(full_table,
                     !(Domain  %in% c("k:Eukaryota", "", NA)) &
                       !(Kingdom %in% c("k:Bacteria", "k:Eukaryota:nucl", NA)))

### изменить порядок столбцов 
full_table <- full_table[c(colnames(full_table[,1:141]),'Kingdom', 'Domain', 'Phylum', 'Class','Order', 'Family', 'Genus', 'Species')]

### побавить таксономию 
tax <- (ncol(full_table) - 7):ncol(full_table)   # последние 8 столбцов — таксономия

full_table[full_table == ""] <- NA
for (j in tax[-1]) {
  empty <- is.na(full_table[[j]])
  full_table[[j]][empty] <- full_table[[j - 1]][empty]
}

### удалить одиночные и двойные чтения
full_table <- subset(full_table, apply(full_table[,2:(ncol(full_table) - 8)] , 1, sum) > 2)

### удалить лишние таксоны 
full_table <- subset(full_table, !(full_table$Phylum %in% c('p:Opisthokonta-Fungi','p:Opisthokonta-Metazoa','p:Streptophyta-Streptophyta_X')))
full_table <- subset(full_table, full_table$Domain != 'd:Cryptista:nucl')

### создать саммари по переменным 
dir.create('finish_vis/env_factors',showWarnings = F, recursive = T)
capture.output(summary(mapping_file[,6:13]), file = "finish_vis/env_factors/factors_summary.txt")

### исследовать переменные 
par(mfrow = c(2, 4))
for (col in names(mapping_file)[6:13]) {
  hist(mapping_file[[col]], main = col, xlab = "", col = "steelblue")
}

### посмотреть корреляции факторов и сохранить результаты 
library(ggcorrplot)
# Вычисление корреляционной матрицы
corr_matrix <- cor(mapping_file[, 6:13], use = "complete.obs", method = "spearman")

# Вычисление матрицы p-значений
p_matrix <- cor_pmat(mapping_file[, 6:13], method = "spearman")

ggsave(
  'finish_vis/env_factors/spearman_cor_test.pdf',
  plot = ggcorrplot(corr_matrix, p.mat = p_matrix, insig = "blank", lab = TRUE),
  width = 9.5,
  height = 7,
  scale = 1,
  #units = c("in", "cm", "mm"),
  dpi = 300,
  limitsize = F
)

### отдельно таблицу счетов 
count_table <- full_table[,2:(ncol(full_table) - 8)]
count_table <- subset(count_table, select=-c(139:140))

### отдельно таблицу с таксономией 
tax_table <- full_table[,(ncol(full_table) - 7):(ncol(full_table))]
tax_table <- as.matrix(tax_table)

### создаем объект филосек 
OTU = otu_table(count_table, taxa_are_rows = T)
TAX = tax_table(tax_table)
samples = sample_data(mapping_file)
row.names(samples) <- samples$Sample ### задать имена строк 
physeq = phyloseq(OTU, TAX, samples)

### строим кривую разряжения
pdf('finish_vis/rarecurve_plot.pdf')
rarecurve(as(t(otu_table(physeq)), "matrix"), step=50, cex=0.5)
dev.off()

### строим октавные графики 
ds <- amp_load(
  count_table,
  metadata = NULL,
  taxonomy = tax_table,
  fasta = NULL,
  tree = NULL,
  pruneSingletons = FALSE
)


pdf('finish_vis/octave_plot.pdf', width = 15, height = 15)
amp_octave(ds,
           scales = "free_y",
           num_threads = 2
)
dev.off()

### созадим папку для анализа альфа-разнообразия
dir.create('finish_vis/alpha_div', showWarnings = F, recursive = T)

### Подсчитать альфа разнообразие.
alpha_div <- estimate_richness(physeq, split = TRUE, measures = c("Observed","ACE","Chao1", "Shannon", 'Fisher', 'Simpson'))
alpha_div_with_mapping <- cbind(alpha_div, mapping_file)
alpha_div_with_mapping$Sample <- as.character(alpha_div_with_mapping$Sample)

pdf('finish_vis/alpha_div/alpha_div_plot1.pdf', width = 15)
plot_richness(physeq, measures=c("Observed","ACE","Chao1", "Shannon", 'Simpson'), color = 'Fraction_size')
dev.off()

### Боксплоты по размеру фракции 
gg <- ggplot(alpha_div_with_mapping,
             aes(x = factor(Fraction_size),
                 y = Shannon,
                 fill = factor(Fraction_size))) +
  geom_boxplot(na.rm = TRUE) +
  labs(x = "Fraction size", y = "Shannon", fill = "Fraction size")

ggsave(
  'finish_vis/alpha_div/shannon_boxplot_fs.pdf',
  plot = gg,
)

### проверим статистически 
### параметрический тест
summary(aov(alpha_div_with_mapping$Shannon ~ alpha_div_with_mapping$Fraction_size))

### непараметрический тест
kruskal.test(alpha_div_with_mapping$Shannon, alpha_div_with_mapping$Fraction_size)

### Шеннон от минерализации (TDS)
shannon_tds <- ggplot(alpha_div_with_mapping, aes(x = TDS, y = Shannon)) +
  geom_point() +
  labs(x = 'TDS', y = 'Shannon index', colour = NULL) +
  theme_bw()

ggsave('finish_vis/alpha_div/shannon_vs_TDS.pdf', shannon_tds, width = 6, height = 4)

### Проверим зависимость 
fit <- lm(Shannon ~ TDS, alpha_div_with_mapping)
summary(fit)

### проверка допущений: 4 стандартных графика на одной странице
pdf('finish_vis/alpha_div/shannon_TDS_lm_check.pdf', width = 8, height = 8)
par(mfrow = c(2, 2))
plot(fit)
dev.off()
### рассчитать минимальную глубину 
min(sample_sums(physeq))

### провести рарефикацию 
rarefied_otu_table <- rarefy_even_depth(physeq, sample.size = min(sample_sums(physeq)),
                                        rngseed = T, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)

### создаем папку 
dir.create(paste0('finish_vis/beta_div/'), showWarnings = F, recursive = T)

### рассчитать расстояния между образцами
dist <- 'bray'
dist_mx <- vegdist(t(as.data.frame(otu_table(rarefied_otu_table))), method= dist)

### Применяем NMDS
ord <- metaMDS(dist_mx, k = 2)

### собрать данные для визуализации
df <- data.frame(ord$points)
colnames(df) <- c('NMDS1', 'NMDS2')
df <- cbind(df, mapping_file)

### Отрисуем график 
beta_div <- ggplot(df, aes(x = NMDS1, y = NMDS2, colour = Fraction_size)) +
  geom_point() +
  labs(colour = 'Fraction size', subtitle = paste('stress =', round(ord$stress, 2))) +
  theme_bw()

### Сохраним результаты 
ggsave(
  'finish_vis/beta_div/NMDS_bray.pdf',
  plot = beta_div,
)

### выполним permanova 
pm <- adonis2(dist_mx ~ mapping_file$TDS + mapping_file$Fraction_size, permutations = 999)

### сохраним результат 
capture.output(pm, file = 'finish_vis/beta_div/adonis2_bray.txt')

### Анализ таксономии 
dir.create('finish_vis/tax/counts', showWarnings = F, recursive = T)

tax_levels <- c('Domain', 'Phylum', 'Class','Order','Family','Genus', 'Species')
for (tl in tax_levels) {
  aggregated_full_table <- aggregate(full_table[,2:(ncol(full_table) - 8)], by = list(full_table[,tl]), FUN = sum)
  aggregated_full_table_with_procents <- as.data.frame(prop.table(as.matrix(aggregated_full_table[,-1]),2)*100)
  aggregated_full_table_with_procents[,tl] <- aggregated_full_table[,1]
  write.table(aggregated_full_table ,paste0('finish_vis/tax/counts/counts_sums_',tl,'.tsv'), sep = "\t", quote = F, row.names = F)
  write.table(aggregated_full_table_with_procents ,paste0('finish_vis/tax/counts/percents_',tl,'.tsv'), sep = "\t", quote = F, row.names = F)
  
}

### Круговая диаграмма 
### объединяем ASV до уровня типа
phylum <- tax_glom(rarefied_otu_table, taxrank = 'Domain')

### доля каждого типа по всем образцам вместе
df <- data.frame(Phylum = as.vector(tax_table(phylum)[, 'Domain']),
                 Percent = prop.table(taxa_sums(phylum)) * 100)

### редкие типы (<1%) объединяем в Other
df$Phylum[df$Percent < 1] <- 'Other (<1%)'
df <- aggregate(Percent ~ Phylum, df, sum)
df$Phylum <- paste0(df$Phylum, ' (', round(df$Percent, 1), '%)')

### рисуем круговую диаграмму
pie_phylum <- ggplot(df, aes(x = '', y = Percent, fill = Phylum)) +
  geom_col() +
  coord_polar(theta = 'y') +
  theme_void()

ggsave('finish_vis/tax/pie_phylum.pdf', plot = pie_phylum, width = 8, height = 5)

### столбчатые диаграммы по образцам
plot_bar_rerefied <- plot_bar(rarefied_otu_table, fill='Domain') + 
  geom_bar(stat="identity")

ggsave(
  'finish_vis/tax/tax_Domain.pdf',
  plot = plot_bar_rerefied,
  height = 10,
  width = 30,
  limitsize = F
)

library(randomForest)

### создаем папку
dir.create('finish_vis/rf', showWarnings = F, recursive = T)

### таблица: строки — пробы, столбцы — ASV
otu <- t(as.data.frame(otu_table(rarefied_otu_table)))

### случайный лес: по составу ASV угадываем фракцию
set.seed(1)
rf <- randomForest(x = otu, y = factor(mapping_file$Fraction_size), importance = TRUE)
rf

### 20 самых важных ASV
imp <- randomForest::importance(rf, type = 1)[, 1]
top <- names(sort(imp, decreasing = TRUE))[1:20]

### тепловая карта: самые важные ASV сверху, пробы разбиты по фракциям
heat <- plot_heatmap(prune_taxa(top, rarefied_otu_table), method = NULL,
                     taxa.order = rev(top), taxa.label = 'Genus') +
  facet_grid(~Fraction_size, scales = 'free_x', space = 'free_x')

ggsave('finish_vis/rf/heatmap_top20.pdf', plot = heat, width = 12, height = 6)











