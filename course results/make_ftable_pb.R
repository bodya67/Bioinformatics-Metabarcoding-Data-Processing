setwd('/media/bogdan/FF57-FFD2/projects/mb_course/data') ### у вас будет другой путь !

### читаем и чистим файл такс
tax <- read.csv('preproc/pacbio/taxonomy_18S.tsv', sep = '\t', header = F)
### Удаление дубликатов
tax <- tax[!duplicated(tax$V1), ]
write.csv(tax[,c(1,4)], 'preproc/pacbio/taxonomy_18S_fixed.csv', quote = F, row.names = F)
tax <- read.csv('preproc/pacbio/taxonomy_18S_fixed.csv', sep = ',', header = F, skip = 1, row.names = 1,
                col.names = c('asv','Domain', 'Kingdom','Phylum','Class','Order','Family','Genus','Species'))

### Прочитать файл с каунтами 
count <- read.csv('preproc/pacbio/ASVs_counts.tsv', sep = '\t', header = T, row.names = 1)

### мердж и сохранение 
merged <- merge(count, tax, by = 0, sort = F)
write.table(merged, 'preproc/pacbio/table.csv', sep = ",", quote = F, row.names = F)
