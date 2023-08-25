args <-commandArgs(TRUE);##sampleName ##output dir ##identify file
library(ggplot2)
path=read.table(args[3],sep="\t",header=F,quote="")
#Pathway\tko\tEnrichment_Factor\tQ-value\tDEGene_number\n
colnames(path)<-c("Pathway_term","ko","Rich_factor","qvalue","DEGene_number")

if(nrow(path)>20){
	path<-path[1:20,]
}
p<-ggplot(path, aes(Rich_factor,Pathway_term))
p<-p+geom_point(aes(colour=qvalue,size=DEGene_number))+scale_colour_gradientn(colours=rainbow(4),guide = "colourbar") +expand_limits(color=seq(0, 1, by=0.25))
p<-p+ggtitle("Statistics of Pathway Enrichment") + xlab("Rich factor") +ylab("")
p<-p+theme_bw()+theme(axis.text=element_text( color="black", size=10))
p<-p+theme(panel.border=element_rect(colour = "black"))
p<-p+theme(plot.title=element_text(vjust=1), legend.key=element_blank())

#ggsave(paste(args[2],"/",args[1],".","KEGG_pathway_enrichment_scatterplot.png",sep=""), plot=p,type="cairo-png", width=8, height=7, dpi=300)
#ggsave(paste(args[2],"/",args[1],".","KEGG_pathway_enrichment_scatterplot.pdf",sep=""), plot=p, width=8, height=7)
#


png(paste(args[2],"/",args[1],".","KEGG_pathway_enrichment_scatterplot.png",sep=""), width=3000, height=2500, res=300)
print(p)
dev.off()
pdf(paste(args[2],"/",args[1],".","KEGG_pathway_enrichment_scatterplot.pdf",sep=""), width=8, height=7)
print(p)
dev.off()


