library("dada2")
library("ShortRead")
library('ggplot2')
library('icesTAF')

### установить зерно
set.seed(123)

### переход в рабочую директорию. 
setwd('/media/bogdan/FF57-FFD2/projects/mb_course/data') ### У вас будет другой путь !!!

mkdir('reads/illumina/no_primer')

### Читаем названия всех файлов ридов в папке
Fr <- list.files('reads/illumina', pattern = 'R1.fastq')
Rv <- list.files('reads/illumina', pattern = 'R2.fastq')

for (i in 1:length(Fr)) {
  ### Читаем риды
  R1 <- readFastq(paste0('reads/illumina/',Fr[i]))
  R2 <- readFastq(paste0('reads/illumina/',Rv[i]))
  ### Режем праймер
  c1 <- trimLRPatterns(Lpattern = "GCAGTTAAAAAGCTCGTAGT", subject = R1, max.Lmismatch = c(rep(-1, 19), 4))
  c2 <- trimLRPatterns(Lpattern = "TTTAAGTTTCAGCCTTGCG",  subject = R2, max.Lmismatch = c(rep(-1, 18), 3))
  
  # проверяем, что праймер срезан в обоих ридах
  keep <- width(c1) < width(R1) & width(c2) < width(R2) 
  
  writeFastq(c1[keep], paste0('reads/illumina/no_primer/', i, '_R1.fastq.gz'))
  writeFastq(c2[keep], paste0('reads/illumina/no_primer/', i, '_R2.fastq.gz'))
  
}

### Прочитать файл 
readLines(gzfile("reads/illumina/1_R1.fastq"))[1:12]

##################################### Проверка качества и фильтрация
#####################################
#####################################

dir.create('preproc/illumina/vis', recursive = T)
dir <- 'preproc/illumina'

### Прочитать пути к файлам
forward_reads <- sort(paste0('reads/illumina/no_primer/', list.files('reads/illumina/no_primer/', pattern="_R1.fastq.gz")))
reverse_reads <- sort(paste0('reads/illumina/no_primer/', list.files('reads/illumina/no_primer/', pattern="_R2.fastq.gz")))

### создать файл образцов 
samples <- gsub('_R1.fastq.gz','',list.files('reads/illumina/no_primer/', pattern="_R1.fastq.gz"))
forward_reads_check <- as.data.frame(forward_reads)
forward_reads_check$sample <- as.data.frame(samples)

### Создаем пути к чистым файлам 
filtered_forward_reads <- paste0(dir, '/filtered/', samples, "_R1_filtered.fastq")
filtered_reverse_reads <- paste0(dir, '/filtered/', samples, "_R2_filtered.fastq")

### Оценка качества ридов
f_reads_quality <- plotQualityProfile(forward_reads)
r_reads_quality <- plotQualityProfile(reverse_reads)
pdf(paste0(dir,'/vis/q_no_filt.pdf'), height = 2*length(samples))
gridExtra::grid.arrange(f_reads_quality + facet_wrap(~file, ncol = 1) + geom_vline(xintercept=as.numeric(c(200,250,270)), linetype=4, colour="black"), 
                        r_reads_quality + facet_wrap(~file, ncol = 1) + geom_vline(xintercept=as.numeric(c(200,250,270)), linetype=4, colour="black"), ncol = 2)
dev.off()

filtered_out <- filterAndTrim(forward_reads, filtered_forward_reads, 
                              reverse_reads, filtered_reverse_reads, 
                              compress = F,
                              multithread=TRUE, 
                              maxEE = c(2,4))

filtered_out <- as.data.frame(filtered_out)
filtered_out$perc <- filtered_out$reads.out*100/filtered_out$reads.in
filtered_out

filtered_forward_reads_quality_plot <- plotQualityProfile(filtered_forward_reads)
filtered_reverse_reads_quality_plot <- plotQualityProfile(filtered_reverse_reads)
pdf(paste0(dir,'/vis/q_filtered.pdf'), height = 2*length(samples))
gridExtra::grid.arrange(filtered_forward_reads_quality_plot + facet_wrap(~file, ncol = 1) + geom_vline(xintercept=as.numeric(c(200,250,270)), linetype=4, colour="black"), 
                        filtered_reverse_reads_quality_plot + facet_wrap(~file, ncol = 1) + geom_vline(xintercept=as.numeric(c(200,250,270)), linetype=4, colour="black"), ncol = 2)
dev.off()


### Построение модели ошибок 
err_forward_reads <- learnErrors(filtered_forward_reads, nbases = 1e8, multithread=TRUE)
err_reverse_reads <- learnErrors(filtered_reverse_reads, nbases = 1e8, multithread=TRUE)

### Нарисуем модель ошибок 
err_forward_reads_plot <-plotErrors(err_forward_reads, nominalQ=TRUE)
err_reverse_reads_plot <- plotErrors(err_reverse_reads, nominalQ=TRUE)

pdf(paste0(dir,'/vis/f_err_qulity.pdf'))
err_forward_reads_plot
dev.off()
pdf(paste0(dir,'/vis/r_err_qulity.pdf'))
err_reverse_reads_plot
dev.off()
 
### Дерепликация последовательностей 
derep_forward <- derepFastq(filtered_forward_reads, verbose=TRUE)
names(derep_forward) <- samples 
derep_reverse <- derepFastq(filtered_reverse_reads, verbose=TRUE)
names(derep_reverse) <- samples

### Шумоподавление и генерация ASV
dada_forward <- dada(derep_forward, err=err_forward_reads, multithread=TRUE, pool= F)
dada_reverse <- dada(derep_reverse, err=err_reverse_reads, multithread=TRUE, pool= F)

### Мердж ридов
merged_amplicons <- mergePairs(dada_forward, derep_forward, dada_reverse, derep_reverse, minOverlap = 18)

### Создать таблицу сиквенсов или count table 
seqtab <- makeSequenceTable(merged_amplicons)

### проверить размер
pdf(paste0(dir,'/vis/Distribution_of_sequence_lengths_before.pdf'))
hist(nchar(getSequences(seqtab)), main="Distribution of sequence lengths")
dev.off()

### фильтрация по размеру последовательности и отрисовка 
seqtab_filtered <- seqtab[,nchar(colnames(seqtab)) %in% 400:500] 

pdf(paste0(dir,'/vis/Distribution_of_sequence_lengths_after.pdf'))
hist(nchar(getSequences(seqtab_filtered)), main="Distribution of sequence lengths")
dev.off()

### поиск и удаление химерных последовательностей 
seqtab.nochim <- removeBimeraDenovo(seqtab_filtered, method = "pooled", multithread=T, verbose=T)
sum(seqtab.nochim)/sum(seqtab_filtered)

### саммари 
getN <- function(x) sum(getUniques(x))
summary_tab <- data.frame(row.names=samples, dada2_input=filtered_out[,1], filtered=filtered_out[,2], dada_f=sapply(dada_forward, getN), dada_r=sapply(dada_reverse, getN), merged=sapply(merged_amplicons, getN), nonchim=rowSums(seqtab.nochim), final_perc_reads_retained=round(rowSums(seqtab.nochim)/filtered_out[,1]*100, 1))

summary_tab

write.table(summary_tab, paste0(dir,'/dada2_summary.txt'), sep="\t", quote=F)

### получение итоговых файлов 

# даем адекватные имена 
asv_seqs <- colnames(seqtab.nochim)
asv_headers <- vector(dim(seqtab.nochim)[2], mode="character")

for (i in 1:dim(seqtab.nochim)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep="_")
}


# Сохранить файл последовательностей 
asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, paste0(dir,'/ASVs.fa'))

# count table:
asv_tab <- t(seqtab.nochim)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, paste0(dir,'/ASVs_counts.txt'), sep="\t", quote=F)



















