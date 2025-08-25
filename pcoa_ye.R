setwd("D:/BaiduSyncdisk/Szu_summer_result/03_PCOA&NMDS/fungus/RT/")
###增加置信区间椭圆线函数
#p: ggplot2返回的对象
#x,y: 主成分的列名
#group: 分组列
#ellipse_pro: 置信区间，默认0.95
#linetype可选类型: blank, solid, dashed, dotted, dotdash, longdash, twodash
#colour：颜色
#lwd：线的粗细
##自定义函数1
add_ellipase <- function(p, x="PC1", y="PC2", group="group",
                         ellipase_pro = 0.95,
                         linetype="dashed",
                         colour = "black",
                         lwd = 2,...){
  obs <- p$data[,c(x, y, group)]
  colnames(obs) <- c("x", "y", "group")
  ellipse_pro <- ellipase_pro
  theta <- c(seq(-pi, pi, length = 50), seq(pi, -pi, length = 50))
  circle <- cbind(cos(theta), sin(theta))
  ell <- ddply(obs, 'group', function(x) {
    if(nrow(x) <= 2) {
      return(NULL)
    }
    sigma <- var(cbind(x$x, x$y))
    mu <- c(mean(x$x), mean(x$y))
    ed <- sqrt(qchisq(ellipse_pro, df = 2))
    data.frame(sweep(circle %*% chol(sigma) * ed, 2, mu, FUN = '+'))
  })
  names(ell)[2:3] <- c('x', 'y')
  
  ell <- ddply(ell, .(group) , function(x) x[chull(x$x, x$y), ])
  p <- p + geom_polygon(data = ell, aes(x=x,y=y,group = group), 
                        colour = colour,
                        alpha = 1,fill = NA,
                        linetype=linetype,
                        lwd =lwd)
  return(p)
}
#------------------------------------------------------------------
###自定义函数差异检验函数
#---------------------------start copy----------------------
#在计算所有组总体差异时，还计算两两之间差异
pairwise.adonis2 <-function(x,factors, p.adjust.m="bonferroni"){
  library(vegan)
  
  all.ado <- adonis(x~ factors,permutations = 999)
  
  if (length(unique(factors)) == 2) {
    return(all.ado)
  }  else if (length(unique(factors)) > 2)  {
    co = as.matrix(combn(unique(factors),2))
    pairs = c()
    adonis.F.Model =c()
    adonis.R2 = c()
    adonis.p.value = c()
    for(elem in 1:ncol(co)){
      nl <- factors %in%c(as.character(co[1,elem]),as.character(co[2,elem]))
      #ad = adonis2(as.matrix(x)[nl,nl] ~ factors[nl])
      #pairs =c(pairs,paste(co[1,elem],'vs',co[2,elem]))
      #F.Model =c(F.Model,ad$F[1])
      #R2 = c(R2,ad$R2[1]);
      #p.value = c(p.value,ad$`Pr(>F)`[1])
      ad = adonis(as.matrix(x)[nl,nl] ~ factors[nl])
      pairs =c(pairs,paste(co[1,elem],'vs',co[2,elem]))
      adonis.F.Model =c(adonis.F.Model,ad$aov.tab[1,4])
      adonis.R2 = c(adonis.R2,ad$aov.tab[1,5])
      adonis.p.value = c(adonis.p.value,ad$aov.tab[1,6])
    }
    
    adonis.p.adjusted =p.adjust(adonis.p.value,method=p.adjust.m)
    pairw.res = data.frame(pairs,adonis.F.Model,adonis.R2,adonis.p.value,adonis.p.adjusted)
    pairw.res[,1] <- as.character(pairw.res[,1])
    
    ado.res <- pairw.res
    ado.res <- rbind(ado.res[1,],ado.res)
    ado.res[1,1] <- "all"
    ado.res[1,2:5] <- c(all.ado$aov.tab[1,4:6],NA)
    
    return(ado.res)
  } else {
    print("Someting Wrong!!!!!")
  }
  
}

#---------------------------end copy----------------------
#---------------------------start copy----------------------
##在计算所有组总体差异时，还计算两两之间差异
pairwise.anosim <-function(x,factors, p.adjust.m="bonferroni"){
  library(vegan)
  
  all.ano <- anosim(x, factors)
  
  if (length(unique(factors)) == 2) {
    return(all.ano)
    
  }  else if (length(unique(factors)) > 2)  {
    co = as.matrix(combn(unique(factors),2))
    pairs = c()
    anosim.R2 = c()
    anosim.p.value = c()
    for(elem in 1:ncol(co)){
      nl <- factors %in%c(as.character(co[1,elem]),as.character(co[2,elem]))
      #ad = adonis2(as.matrix(x)[nl,nl] ~ factors[nl])
      #pairs =c(pairs,paste(co[1,elem],'vs',co[2,elem]))
      #F.Model =c(F.Model,ad$F[1])
      #R2 = c(R2,ad$R2[1]);
      #p.value = c(p.value,ad$`Pr(>F)`[1])
      an = anosim(as.matrix(x)[nl,nl],factors[nl])
      pairs =c(pairs,paste(co[1,elem],'vs',co[2,elem]))
      anosim.R2 = c(anosim.R2,an$statistic)
      anosim.p.value = c(anosim.p.value,an$signif)
    }
    
    anosim.p.adjusted =p.adjust(anosim.p.value,method=p.adjust.m)
    pairw.res = data.frame(pairs,anosim.R2,anosim.p.value,anosim.p.adjusted)
    pairw.res[,1] <- as.character(pairw.res[,1])
    
    ano.res <- pairw.res
    ano.res <- rbind(ano.res[1,],ano.res)
    ano.res[1,1] <- "all"
    ano.res[1,2:4] <- c(all.ano$statistic,all.ano$signif,NA)
    
    return(ano.res)
    
  } else {
    print("Someting Wrong!!!!!")
  }
}
###end copy----------------------
library(vegan)
library(ggplot2)
library(plyr)
#读取OTU丰度表格
com <- read.table(file="D:/BaiduSyncdisk/SZU_Summer/sum_bacterium_data/31deblur_ano_hybrid_results/74different_abundance/Total_sum_bacterium_ASV.txt",header=T,row.names = 1,sep='\t',check.name = F)

#对矩阵转置
com <- t(com)

#读取行名
rownm <- rownames(com)
rownm
#修改行名
#分割字符串
#library(stringr)
#rownm
#rownm1 <- str_split_fixed(rownm,".so",n=2)
#rownm1
#rownm1[,1]
#rownames(com) <-  rownm1[,1]
#读取样品分组信息
md <- read.table(file="D:/BaiduSyncdisk/SZU_Summer/sum_bacterium_data/summer_Bacterium_group.txt",header=T,sep='\t',check.name = F)
md <-md[,-2]
md[1:6,1:2]
rownames(md) <- md$sample_ID#提取md表格列名
md
md <- md[rownames(com),]
md
###计算不同样品之间的bray-curtis距离。
bray_dis<- vegdist(com,method="bray")
bray_dis
#差异检验
anosim<-pairwise.anosim(bray_dis,md$group)
anosim
adonis<-pairwise.adonis2(bray_dis,md$group)
adonis
###PCoA分析
pcoa_res <- prcomp(bray_dis, scal = T)#对数据标准化处理
#pcoa_res <- prcomp(bray_dis, scal = F)#读数据不做标准化处理
#自定义颜色
mycol <- c("#4473c5","#ed7e32")
#PCoA结果提取样品坐标等画图信息
 ##样品坐标信息
pcoa_res$x
dim2 <- pcoa_res$x[,1:2]
 dim2 <- as.data.frame(dim2) 
 dim2
##PC1和PC2解释度(即坐标轴标签)
pv <- summary(pcoa_res)$importance[2, ]
pv
           
pc1_pv <- paste0(round( pv['PC1'],digits = 3) * 100, "%")
pc2_pv <- paste0(round( pv['PC2'],digits = 3) * 100, "%")
dim2$group <- as.factor(md$group)#将md表格group这一列提取出来并添加给表格dim2一列group
dim2$label <- md$name
#画出各个样本在二维空间的点
 p <- ggplot(dim2) + 
geom_point(aes(x=PC1, y=PC2, color=group), size=8, #点的大小
                        shape=20,#点的形状
                        alpha=0.8) +
scale_color_manual(values = mycol[1:length(unique(dim2$group))]) + #如果使用默认的颜色，就在下面这行前面加个#
#geom_text(aes(x=PC1, y=PC2, color=group, label = label))+  #标记采样点信息
theme_bw() + #去除背景色
guides(color=guide_legend(title = NULL)) +#图例
theme(panel.grid =element_blank(),
legend.background = element_blank(), #移除整体边框
legend.position = c(0.85,0.9), #图例相对坐标
legend.text = element_text(size=12)) +    #图例文字大小
xlab(paste0("PC1 ( ", pc1_pv," variance )"))+  #添加x坐标
ylab(paste0("PC2 ( ", pc2_pv," variance )"))  #添加y坐标
          
p
###添加圈圈
           p1 <- add_ellipase(p,group='group' ,ellipase_pro = 0.95,colour = "black",linetype=2,lwd=0.2)
           p1
ggsave(filename = "1209PCOA_bacteria.pdf",width = 6.5,height = 6.5)
           
           
           
           
           
           