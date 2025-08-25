library(vegan)

##读入文件
#OTU 丰度表
otu <- read.delim('D:/BaiduSyncdisk/SZU_Summer/sum_bacterium_data/31deblur_ano_hybrid_results/02rarefied-21009-table.txt', row.names = 1, sep = '\t', stringsAsFactors = FALSE, check.names = FALSE)
otu <- data.frame(t(otu))

#样本分组文件
group <- read.delim('D:/BaiduSyncdisk/SZU_Summer/sum_bacterium_data/summer_Bacterium_group.txt', sep = '\t', stringsAsFactors = FALSE)
group <- group[, c("sample_ID", "group")]
# 假设你的数据框名为 group
colnames(group)[colnames(group) == "sample_ID"] <- "name"

##ANOSIM 分析（所有分组间比较，即整体差异）
#根据 group$site 这一列分组进行 ANOSIM 分析检验组间差异，基于 999 次置换，详情 ?anosim

#（1）直接输入 OTU 丰度表，在参数中指定距离类型
#使用 Bray-Curtis 距离测度
anosim_result <- anosim(otu, group$group, distance = 'bray', permutations = 999)

#（2）或者首先根据丰度表计算群落间距离，仍然使用 Bray-Curtis 距离测度，详情 ?vegdist
#dis1 <- vegdist(otu, method = 'bray')
#再将所的距离数据作为输入
#anosim_result <- anosim(dis1, group$group, permutations = 999)



#查看结果
summary(anosim_result)
#或者
names(anosim_result)
anosim_result$signif	#p 值
anosim_result$statistic	#R 值

#作图展示
pdf("anosim_bacteria.pdf", width = 10, height = 5)
plot(anosim_result, col = c('gray', '#df5d5c', '#f88a10', '#15adbb',  '#b67fb3'))
dev.off()

##ANOSIM 分析（使用循环处理，进行小分组间比较，如两组间）
#推荐使用 OTU 丰度表作为输入数据，每次筛选分组后重新计算样本距离，避免由于样本数减少可能导致的距离变动而造成误差
group_name <- unique(group$group)

dir.create('rare_anosim_two', recursive = TRUE)
anosim_result_two <- NULL
for (i in 1:(length(group_name) - 1)) {
	for (j in (i + 1):length(group_name)) {
		group_ij <- subset(group, group %in% c(group_name[i], group_name[j]))
		otu_ij <- otu[group_ij$name, ]
		anosim_result_otu_ij <- anosim(otu_ij, group_ij$group, permutations = 999, distance = 'bray')	#Bray-Curtis 距离测度，基于 999 次置换
		anosim_result_two <- rbind(anosim_result_two, c(paste(group_name[i], group_name[j], sep = '/'), 'Bray-Curtis', anosim_result_otu_ij$statistic, anosim_result_otu_ij$signif))
		
		#每次循环输出图片
		pdf(paste('rare_anosim_two/rare_anosim.', group_name[i], '_', group_name[j], '.pdf', sep = ''), width = 7, height = 5)
		plot(anosim_result_otu_ij, col = c('gray', '#15adbb',  '#b67fb3'))
		dev.off()
	}
}

#带 R 值和 p 值的表格
anosim_result_two <- data.frame(anosim_result_two, stringsAsFactors = FALSE)
names(anosim_result_two) <- c('group', 'distance', 'R', 'P_value')

#可选添加 p 值校正过程，例如 Benjamini 校正
anosim_result_two$P_value <- as.numeric(anosim_result_two$P_value)
anosim_result_two$P_adj_BH <- p.adjust(anosim_result_two$P_value, method = 'BH')

write.table(anosim_result_two, 'rare_anosim_two/Rare_ANOSIM.result_two.txt', row.names = FALSE, sep = '\t', quote = FALSE, na = '')
