## --------------------------------------------------------------

pvalFilter=0.05       #pvalue过滤条件
mrFile="table.MRresult.csv"        #孟德尔随机化分析的结果文件
pleFile="table.pleiotropy.csv"     #多效性的结果文件
snpFile="table.SNP.csv"             #SNP的文件

#读取孟德尔随机化的结果文件
rt=read.csv(mrFile, header=T, sep=",", check.names=F)

#对孟德尔随机化分析的结果进行过滤
rt1=rt[rt$nsnp==1 & rt$method=="Wald ratio",,drop=F]
rt2=rt[rt$nsnp>1 & rt$method=="Inverse variance weighted",,drop=F]
ivwRT=rbind(rt1, rt2)
ivwRT=ivwRT[(ivwRT$pval<pvalFilter),]

#提取OR值方向一致的基因
ivw=data.frame()
for(Expo in unique(ivwRT$id.exposure)){
	ExpoData=rt[rt$id.exposure==Expo,,drop=F]
	if(sum(ExpoData$or>1)==nrow(ExpoData) | sum(ExpoData$or<1)==nrow(ExpoData)){
		ivw=rbind(ivw, ivwRT[ivwRT$id.exposure==Expo,])
	}
}

#读取多效性的结果文件
pleRT=read.csv(pleFile, header=T, sep=",", check.names=F)
#剔除多效性pvalue小于0.05的基因
pleRT=pleRT[!is.na(pleRT$pval),]
pleRT=pleRT[pleRT$pval<0.05,]
ExpoLists=as.vector(pleRT$exposure)
outTab=ivw[!(ivw$exposure %in% ExpoLists),]

#输出显著性的结果
outTab=outTab[order(outTab$pval),]
outTab=outTab[!duplicated(outTab$exposure),]
write.csv(outTab, file="sig.MRresult.csv", row.names=F)

#读取SNP的文件,提取显著基因的SNP
snpRT=read.csv(snpFile, header=T, sep=",", check.names=F)
snpRT=snpRT[snpRT$exposure %in% as.vector(outTab$exposure),]
write.csv(snpRT, file="sig.SNP.csv", row.names=F)
