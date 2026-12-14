library(dada2)
library(ggplot2)
library('icesTAF')

### создать рабочую директорию 
dir.create('preproc/pacbio/vis', recursive = T)

### Обрезать праймеры 
FR <- "GGCAAGTCTGGTGCCAG"
RR <- "GACGAGGCATTTGGCTACCTT"

### указываем пути к файлам 
fn <- paste0('reads/pacbio/', sort(list.files('reads/pacbio/',pattern=".fastq.gz")))

### риды без праймеров 
nop <- file.path("reads/pacbio", "no_primer", basename(fn))

### Обрезка праймеров
prim <- removePrimers(fn, nop, primer.fwd=FR, primer.rev=dada2:::rc(RR), orient=TRUE, verbose=TRUE)

### Проверка качества 
q_no_filt <- plotQualityProfile(nop) + ggplot2::facet_wrap(~file, ncol = 1)
pdf('preproc/pacbio/vis/q_no_filt.pdf', width = 14, height = 3 * length(nop))
q_no_filt
dev.off()

### Фильтрация по качеству 
filt <- file.path('preproc/pacbio', "filtered", basename(fn))
track <- filterAndTrim(nop, filt, 
                       multithread=TRUE,
                       minLen=2500, 
                       maxLen=6000, 
                       maxN=0, 
                       maxEE=2, 
                       verbose=TRUE, 
                       compress = F)


colnames(track) <- c('filt.in','filt.out')
colnames(prim) <- c('prim.in','prim.out')
summary <- cbind(prim, track)
summary

q_filtered <- plotQualityProfile(filt) + ggplot2::facet_wrap(~file, ncol = 1)
pdf('preproc/pacbio/vis/q_filtered.pdf', width = 14, height = 3 * length(filt))
q_filtered
dev.off()

### дерепликация 
drp <- derepFastq(filt, verbose=TRUE)

### построить модель ошибок 
err <- learnErrors(drp, BAND_SIZE=32, multithread=TRUE, errorEstimationFunction=dada2:::PacBioErrfun)

### отрисовать модель ошибок 
err_plot <-plotErrors(err, nominalQ=TRUE)
pdf(paste0('preproc/pacbio/vis/err.pdf'))
err_plot
dev.off()

### Шумоподавление 
dd <- dada(drp, err=err, BAND_SIZE=32, multithread=TRUE, pool=FALSE)

### генерация таблицы count 
seqtab <- makeSequenceTable(dd)

### Удаление химер 
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "pooled", multithread=T, verbose=T)
sum(seqtab.nochim)/sum(seqtab)

### Посмотреть размеры ASV
pdf(paste0('preproc/pacbio/vis/Distribution_of_sequence_lengths.pdf'))
hist(nchar(getSequences(seqtab.nochim)), main="Distribution of sequence lengths")
dev.off()

### Саммари 
getN <- function(x) sum(getUniques(x))
final_summary <- data.frame(prim_in=summary[,1], prim_out=summary[,2], filt_in=summary[,3], filt_out=summary[,4], dada=sapply(dd, getN), nonchim=rowSums(seqtab.nochim), final_perc=round(rowSums(seqtab.nochim)/summary[,1]*100,1))
final_summary
write.table(final_summary, 'preproc/pacbio/dada2_summary.tsv', sep="\t", quote=F)

### Сформировать файл ASV
asv_seqs <- colnames(seqtab.nochim)
asv_headers <- vector(dim(seqtab.nochim)[2], mode="character")

for (i in 1:dim(seqtab.nochim)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep="_")
}

asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, paste0('preproc/pacbio/ASVs.fa'))

### Создать и сохранить таблицу count 
asv_tab <- t(seqtab.nochim)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, paste0('preproc/pacbio/ASVs_counts.tsv'), sep="\t", quote=F)
















