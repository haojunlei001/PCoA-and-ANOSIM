library(vegan)

otu <- read.delim('D:/BaiduSyncdisk/SZU_Summer/sum_bacterium_data/31deblur_ano_hybrid_results/02rarefied-21009-table.txt', row.names = 1, sep = '\t', stringsAsFactors = FALSE, check.names = FALSE)
otu <- data.frame(t(otu))

group <- read.delim('D:/BaiduSyncdisk/SZU_Summer/sum_bacterium_data/summer_Bacterium_group.txt', sep = '\t', stringsAsFactors = FALSE)
group <- group[, c("sample_ID", "group")]

colnames(group)[colnames(group) == "sample_ID"] <- "name"

anosim_result <- anosim(otu, group$group, distance = 'bray', permutations = 999)


summary(anosim_result)

names(anosim_result)
anosim_result$signif	#p
anosim_result$statistic	#R

pdf("anosim_bacteria.pdf", width = 10, height = 5)
plot(anosim_result, col = c('gray', '#df5d5c', '#f88a10', '#15adbb',  '#b67fb3'))
dev.off()

group_name <- unique(group$group)

dir.create('rare_anosim_two', recursive = TRUE)
anosim_result_two <- NULL
for (i in 1:(length(group_name) - 1)) {
	for (j in (i + 1):length(group_name)) {
		group_ij <- subset(group, group %in% c(group_name[i], group_name[j]))
		otu_ij <- otu[group_ij$name, ]
		anosim_result_otu_ij <- anosim(otu_ij, group_ij$group, permutations = 999, distance = 'bray')	
		anosim_result_two <- rbind(anosim_result_two, c(paste(group_name[i], group_name[j], sep = '/'), 'Bray-Curtis', anosim_result_otu_ij$statistic, anosim_result_otu_ij$signif))
		
		
		pdf(paste('rare_anosim_two/rare_anosim.', group_name[i], '_', group_name[j], '.pdf', sep = ''), width = 7, height = 5)
		plot(anosim_result_otu_ij, col = c('gray', '#15adbb',  '#b67fb3'))
		dev.off()
	}
}


anosim_result_two <- data.frame(anosim_result_two, stringsAsFactors = FALSE)
names(anosim_result_two) <- c('group', 'distance', 'R', 'P_value')


anosim_result_two$P_value <- as.numeric(anosim_result_two$P_value)
anosim_result_two$P_adj_BH <- p.adjust(anosim_result_two$P_value, method = 'BH')

write.table(anosim_result_two, 'rare_anosim_two/Rare_ANOSIM.result_two.txt', row.names = FALSE, sep = '\t', quote = FALSE, na = '')

