# setwd("/Users/fa8/Desktop/BOTSEQ/EPITHELIOIDS_N24_S25")
setwd("Code_and_Data")

library(dndscv)
library(sigfit)
library(lsa) # for cosine similarity	
data("cosmic_signatures_v3.2")	

burdens     = read.table("Data/BURDENS.tsv",sep="\t",header=T)
muts        = read.table("Data/NS_final_muts.tsv",sep="\t",header=T)
dx          = read.table("Data/coverage_info.tsv",sep="\t",row.names=1,header=T)
panel_genes = read.table("Data/Sanger_TERT-v4_TE-95148282_hg19_highstringencyfilter_buccal_gene_list.tsv",sep="\t",header=T)
uvafs       = read.table("Data/SN_vs_WE.uvafs",sep="\t",header=T)
sigs        = read.table("Data/5sigs_refitted_onto_WEs.signatures.tsv",sep="\t",header=T,row.names=1)
refdb       = "Data/RefCDS_GRCh37_v1.NSXupdate.Rdat"


##########################################################################################
# Calculate indel burdens and confidence intervals
 burdens$indel_burden = burdens$indels/burdens$calls
 burdens$indel_burden_lci = sapply(1:nrow(burdens), function(x) poisson.test(burdens[x,"indels"])$conf.int[1]/burdens[x,"calls"])
 burdens$indel_burden_uci = sapply(1:nrow(burdens), function(x) poisson.test(burdens[x,"indels"])$conf.int[2]/burdens[x,"calls"])

# Add unbiased VAFs and other stuff:
 muts$unbiased_VAF = (muts$bam_mut-muts$times_called)/(muts$bam_cov-muts$duplex_cov)
 muts$unbiased_VAF = pmax(muts$unbiased_VAF,0)
 muts$donor = sapply(muts$sampleID,function(x) unlist(strsplit(x,"_"))[1])
 muts$tissue = sapply(muts$sampleID,function(x) unlist(strsplit(x,"_"))[2])
 muts$donor_tissue = paste(muts$donor, muts$tissue,sep="_")
 muts$mut_id = paste(muts$sampleID,muts$chr,muts$pos,muts$ref,muts$mut,sep=":")

# Add info on mutations: genes, impact...:
 genes_in_panel = panel_genes[grep("FullGene",panel_genes$target_type),"gene"]
 dx_vec = dx[genes_in_panel,"dplx_cov_mean"]
 names(dx_vec) = genes_in_panel
 ann = dndscv(muts,dc=dx_vec,gene_list=genes_in_panel,max_muts_per_gene_per_sample=Inf,max_coding_muts_per_sample=Inf)$annotmuts
 # ann = ann[which(ann$gene %in% drivers & ann$impact != "Synonymous"),]
 ann$id = paste(ann$sampleID,ann$chr,ann$pos,ann$ref,ann$mut,sep=":")
 ann = ann[!duplicated(ann$id),]
 rownames(ann) = ann$id
 rownames(muts) = muts$mut_id
 muts$driver = 0
 muts$gene_name = "NA"
 muts[rownames(ann), "gene_name"] = ann$gene
 muts$impact = "NA"
 muts[rownames(ann), "impact"] = ann$impact

# Run dndscv for each tissue separately
 # make unique by donor_tissue for driver discovery:
 muts_ = muts[!duplicated(muts[,c("donor_tissue","chr","pos","ref","mut")]),]
 # dndscv by tissue type:
 dds = list()
 drivers = list()
 genes_in_panel = panel_genes[grep("FullGene",panel_genes$target_type),"gene"]
 dx_vec = dx[genes_in_panel,"dplx_cov_mean"]
 names(dx_vec) = genes_in_panel
 for(tissue in unique(muts_$tissue)) {
 	dds[[tissue]] = dndscv(muts_[which(muts_$tissue==tissue),],dc=dx_vec,gene_list=genes_in_panel,max_muts_per_gene_per_sample=Inf,max_coding_muts_per_sample=Inf,refdb=refdb)
 	cat(tissue,"\n")
 	print(dds[[tissue]]$sel_cv[1:10,c("gene_name","n_syn","n_mis","n_non","n_spl","n_ind","wmis_cv","wnon_cv","wspl_cv","wind_cv","qglobal_cv")])
 	drivers[[tissue]] = dds[[tissue]]$sel_cv[which(dds[[tissue]]$sel_cv$qglobal_cv<0.01),"gene_name"]
 }


##########################################################################################
# Histograms of clonality: 
 mm_ = muts[grep("TS",muts$sampleID,invert=T),]
 # remove longitudinal from this
 mm_ = mm_[grep("878",mm_$sampleID,invert=T),]
 mm_ = mm_[grep("900_BL_.._[BD]",mm_$sampleID,invert=T),]
 mm_ = mm_[!duplicated(mm_[,c("donor_tissue","chr","pos","ref","mut")]),]
 driver_muts = data.frame()
 par(mfrow=c(1,6))
 for(tissue in c("SK","BM","OE","T","BL","U")) { #unique(mm_$tissue)) {
 	kk  = hist(pmin(mm_[which(mm_$tissue==tissue),"unbiased_VAF"],0.05),main=tissue,xlim=c(0,0.05),xlab="Unbiased VAF",border=F,col="gray",breaks=10,prob=T,las=1,yaxt="n",ylab="Percentage")
 	kk2 = hist(pmin(mm_[which(mm_$tissue==tissue & mm_$gene_name %in% drivers[[tissue]] & mm_$impact != "Synonymous"),"unbiased_VAF"],0.05),main=tissue,xlim=c(0,0.05),xlab="Unbiased VAF",border=F,col=rgb(0.7,0.2,.2,.5),add=T,breaks=kk$breaks,prob=T)
 	axis(2,at=c(0,50,100,150,200), label=round(c(0,50,100,150,200)/sum(kk$density)*100))

 	#abline(v=0.1,col="orange",lty=2)
 	legend("topright",c("all","driver"),pch=15,col=c("gray", rgb(0.7,0.2,.2,.5)))#c(rgb(0.1,0.5,.9,.5),rgb(0.7,0.2,.2,.5)))
 	rr = mm_[which(mm_$tissue==tissue & mm_$gene_name %in% drivers[[tissue]] & mm_$impact != "Synonymous"),]
 	if(nrow(driver_muts)==0) {
 		driver_muts = rr
 	} else {
 		driver_muts = rbind(driver_muts,rr)
 	}
 }

##########################################################################################
# Driver plots
 pdf("Results/Driver_plot_five_tissues.v3.pdf",width=15,height=8)
 par(mfrow=c(3,5))
 colors   = colorRampPalette(c("firebrick","white"))(5)
 na_color = "lightgray"
 
 # Mut counts
 signif_genes = list()
 for(tissue in c("T","SK","BM","OE","BL")) {
 	sel = dds[[tissue]]$sel_cv
 	these = sel[which(sel$qglobal_cv<0.1),"gene_name"]
 	signif_genes[[tissue]] = these
 	genes2plot = these
 	drivers = these
 	dndsout_ref = dds[[tissue]]
 	nmuts = as.matrix(dndsout_ref$sel_cv[,2:6])
 	rownames(nmuts) = dndsout_ref$sel_cv$gene_name
 	nmuts = nmuts[genes2plot,]
 	subs_per_gene = t(nmuts)
 	rownames(subs_per_gene) = c("Synonymous","Missense","Nonsense","Splice","Indels")
 	colvec = c("grey70","cadetblue","darkorchid4","darkorchid2","chocolate3")
 	pos = barplot(subs_per_gene, las=2, col=colvec, border=NA, ylim=c(0, max(colSums(subs_per_gene))+30), ylab="Total mutations",main=tissue)
 	legend("topright",y=max(apply(subs_per_gene,2,sum))*1.09,legend=rownames(subs_per_gene),fill=colvec,border=NA,box.col=NA)
 	verticalbar = mean(pos[(0:1)+length(drivers)])
 	abline(v=verticalbar)
 	# add q-value heatmap
 	ycoord = max(colSums(subs_per_gene))+8
 	distance = pos[2]-pos[1]
 	for(i in c(1:length(drivers))) {
 		q = dndsout_ref$sel_cv[i,"qglobal_cv"]
 		color_ = colors[5]
 		if(q < 0.1) {
 			color_ = colors[4]
 		}
 		if(q < 0.01) {
 			color_ = colors[3]
 		}
 		if(q < 0.001) {
 			color_ = colors[2]
 		}
 		if(q < 0.0001) {
 			color_ = colors[1]
 		}
 		rect(pos[i]-distance/2+0.1, ycoord,pos[i]+distance/2-0.1,ycoord+30,col=color_,border=F)
 	}
 }
 
 # Coeff. selection
 signif_genes = list()
 for(tissue in c("T","SK","BM","OE","BL")) {
 	sel = dds[[tissue]]$sel_cv
 	these = sel[which(sel$qglobal_cv<0.1),"gene_name"]
 	signif_genes[[tissue]] = these
 	genes2plot = these
 	drivers = these
 	dndsout_ref = dds[[tissue]]
 	obsw = as.matrix(dndsout_ref$sel_cv[,c(7,8,10)])
 	rownames(obsw) = dndsout_ref$sel_cv$gene_name
 	colnames(obsw) = c("Missense","Nonsense+splice","Indels")
 	obsw = obsw[genes2plot,]
 	#obsp = as.matrix(dndsout_ref$sel_cv[,c(11,12,14)]); rownames(obsp) = dndsout_ref$sel_cv$gene_name; obsp = obsp[genes2plot,]; obsw[obsp>0.05] = NA # Masking out P>0.05
 	pos = barplot(t(obsw), beside=T, las=2, col=c("cadetblue","darkorchid3","chocolate3"), border=NA, ylim=c(0,max(obsw,na.rm=T)+10), ylab="dN/dS ratios",main=tissue)
 	legend("topright",y=max(apply(obsw,2,sum))*1.09,legend=colnames(obsw),fill=c("cadetblue","darkorchid3","chocolate3"),border=NA,box.col=NA)
 	abline(h=1, col="grey")
 	abline(v=mean(pos[(0:1)+length(drivers)*3]))
 }
 
 # Mut fractions:
 signif_genes = list()
 for(tissue in c("T","SK","BM","OE","BL")) {
 	sel = dds[[tissue]]$sel_cv
 	these = sel[which(sel$qglobal_cv<0.1),"gene_name"]
 	signif_genes[[tissue]] = these
 	genes2plot = these
 	drivers = these
 	# Calculate these MCFs only with wells:
 	mmm_ = muts[grep("WE",muts$sampleID),]
 	mmm_ = mmm_[which(mmm_$tissue == tissue),]
 	# Recalculate with dndscv including only wells:
 	dndsout_ref = dndscv(mmm_[,c("sampleID","chr","pos","ref","mut")],outp=1,dc=dx_vec,gene_list=genes_in_panel,max_muts_per_gene_per_sample=Inf,max_coding_muts_per_sample=Inf,refdb=refdb)
 	
 	annotmuts = dndsout_ref$annotmuts
 	annotmuts$id = paste(annotmuts$sampleID,annotmuts$chr,annotmuts$pos,annotmuts$ref,annotmuts$mut,sep=":")
 	# To get rid of the CDKN2A problem:
 	annotmuts = annotmuts[!duplicated(annotmuts$id),]
 	mmm_$id = paste(mmm_$sampleID,mmm_$chr,mmm_$pos,mmm_$ref,mmm_$mut,sep=":")
 	rownames(mmm_) = mmm_$id
 	rownames(annotmuts) = annotmuts$id
 	annotmuts = cbind(annotmuts,mmm_[rownames(annotmuts),])
 	
 	nonsyn = annotmuts[which(annotmuts$impact!="Synonymous"),]
 	
 	# With all samples (not only the selected ones):
 	cell_fractions = vector()
 	nonsyn = annotmuts[which(annotmuts$impact!="Synonymous"),]
 	nonsyn = nonsyn[which(!is.na(nonsyn$duplex_vaf)),]
 	for(gene in drivers) {
 		cat(gene,":",sum(nonsyn[which(nonsyn$gene == gene),"duplex_vaf"],na.rm=T)/length(unique(nonsyn$sampleID)) * 2 *100,"\n")
 		cell_fractions[gene] = sum(nonsyn[which(nonsyn$gene == gene),"duplex_vaf"],na.rm=T)/length(unique(nonsyn$sampleID)) * 2 *100
 	}
 	cell_fractions = cell_fractions[genes2plot]
 	pos = barplot(cell_fractions, las=2, col="indianred3", border=F, ylab="% mutant epithelium",main=tissue) #, ylim=c(0,10))
 	pos = barplot(cell_fractions/2, las=2, col="white", border="white",add=T)
 }
 dev.off()
 
####################################################################################
# Signature extraction with sigfit - 3 to 6 signatures
	profs = list.files("Data/TRISUBS",pattern="tsv")
	sample_names = gsub(".trint_subs.tsv","",profs)
	profiles = as.data.frame(matrix(nrow=length(profs),ncol=96))
	rownames(profiles) = sample_names
	for(i in c(1:length(profs))) {
		prof = profs[i]
		sample_name = sample_names[i]
		profile = read.table(paste("Data/TRISUBS/",prof,sep=""),sep="\t",row.names=1,header=T)
		colnames(profiles) = rownames(profile)
		profiles[sample_name,] = profile[,"trint_onto_genome"]
	}
	
	######################
	# 3 de novo signatures
	profiles__ = profiles  #[which(apply(profiles,1,sum)>200),]
	sig_extraction = extract_signatures(profiles__,nsignatures=3,seed=1469,iter=5000)
	signatures = retrieve_pars(sig_extraction,par="signatures")
	plot_spectrum(signatures,pdf_path=paste("Results/3Signatures.pdf",sep=""))
	mcmc_samples_refit <- fit_signatures(counts = profiles,
	                                     signatures = signatures,
	                                     iter = 2000,
	                                     warmup = 1000)
	plot_all(mcmc_samples_refit, out_path=paste("Results/Sigfit.3denovo",sep=""),
	         exp_cex_names=0.9, exp_margin_bottom=14)

	save(mcmc_samples_refit, file=paste("3Results/sig.mcmc_samples_refit.Rdat",sep=""))
	save(signatures, file=paste("Results/3signatures.Rdat",sep=""))
	save(sig_extraction, file=paste("Results/3sig_extraction.Rdat",sep=""))

	######################
	# 4 de novo signatures
	profiles__ = profiles  #[which(apply(profiles,1,sum)>200),]
	sig_extraction = extract_signatures(profiles__,nsignatures=4,seed=1469,iter=5000)
	signatures = retrieve_pars(sig_extraction,par="signatures")
	plot_spectrum(signatures,pdf_path=paste("Results/4Signatures.pdf",sep=""))
	mcmc_samples_refit <- fit_signatures(counts = profiles,
	                                     signatures = signatures,
	                                     iter = 2000,
	                                     warmup = 1000)
	plot_all(mcmc_samples_refit, out_path=paste("Results/Sigfit.4denovo",sep=""),
	         exp_cex_names=0.9, exp_margin_bottom=14)

	save(mcmc_samples_refit, file=paste("Results/4sig.mcmc_samples_refit.Rdat",sep=""))
	save(signatures, file=paste("Results/4signatures.Rdat",sep=""))
	save(sig_extraction, file=paste("Results/4sig_extraction.Rdat",sep=""))

	######################
	# 5 de novo signatures
	profiles__ = profiles  #[which(apply(profiles,1,sum)>200),]
	sig_extraction = extract_signatures(profiles__,nsignatures=5,seed=1469,iter=5000)
	signatures = retrieve_pars(sig_extraction,par="signatures")
	plot_spectrum(signatures,pdf_path=paste("Results/5Signatures.pdf",sep=""))
	mcmc_samples_refit <- fit_signatures(counts = profiles,
	                                     signatures = signatures,
	                                     iter = 2000,
	                                     warmup = 1000)
	plot_all(mcmc_samples_refit, out_path=paste("Sigfit.5denovo",sep=""),
	         exp_cex_names=0.9, exp_margin_bottom=14)

	save(mcmc_samples_refit, file=paste("Results/5sig.mcmc_samples_refit.Rdat",sep=""))
	save(signatures, file=paste("Results/5signatures.Rdat",sep=""))
	save(sig_extraction, file=paste("Results/5sig_extraction.Rdat",sep=""))

	######################
	# 6 de novo signatures
	profiles__ = profiles  #[which(apply(profiles,1,sum)>200),]
	sig_extraction = extract_signatures(profiles__,nsignatures=6,seed=1469,iter=5000)
	signatures = retrieve_pars(sig_extraction,par="signatures")
	plot_spectrum(signatures,pdf_path=paste("Results/6Signatures.pdf",sep=""))
	mcmc_samples_refit <- fit_signatures(counts = profiles,
	                                     signatures = signatures,
	                                     iter = 2000,
	                                     warmup = 1000)
	plot_all(mcmc_samples_refit, out_path=paste("Results/Sigfit.6denovo",sep=""),
	         exp_cex_names=0.9, exp_margin_bottom=14)

	save(mcmc_samples_refit, file=paste("Results/6sig.mcmc_samples_refit.Rdat",sep=""))
	save(signatures, file=paste("Results/6signatures.Rdat",sep=""))
	save(sig_extraction, file=paste("Results/6sig_extraction.Rdat",sep=""))


####################################################################################
# Recalculate exposures for each WE collapsing by tissue-donor 
 profs = list.files("Data/TRISUBS",pattern="tsv")
 sample_names = gsub(".trint_subs.tsv","",profs)
 sample_names = gsub("\\.tsv","",profs)
 profiles = as.data.frame(matrix(nrow=length(profs),ncol=96))
 rownames(profiles) = sample_names
 for(i in c(1:length(profs))) {
 	prof = profs[i]
 	sample_name = sample_names[i]
 	profile = read.table(paste("Data/TRISUBS/",prof,sep=""),sep="\t",row.names=1,header=T)
 	colnames(profiles) = rownames(profile)
 	profiles[sample_name,] = profile[,"trint_onto_genome"]
 }
 profiles = profiles[grep("878",rownames(profiles),invert=T),]
 profiles = profiles[grep("900_BL_.._[BD]",rownames(profiles),invert=T),]
 profiles = profiles[grep("WE",rownames(profiles)),]
 
 donors  = sapply(rownames(profiles), function(x) unlist(strsplit(x,"_"))[1])
 tissues = sapply(rownames(profiles), function(x) unlist(strsplit(x,"_"))[2])
 donor_tissues = unique(paste(donors,tissues,sep="_"))
 for(donor_tissue in donor_tissues) {
 	donor = unlist(strsplit(donor_tissue,"_"))[1]
 	tissue = unlist(strsplit(donor_tissue,"_"))[2]
 	rows = grep(tissue,rownames(profiles),value=T)
 	rows = grep(donor,rows,value=T)
 	cat(donor,tissue,":",rows,"\n")
 	profiles[paste("e",tissue,"_",donor,sep=""),] = apply(profiles[rows,],2,sum)
 }
 profiles = profiles[grep("^e",rownames(profiles)),]
 profiles = profiles[sort(rownames(profiles)),]
 rownames(profiles) = gsub("e","",rownames(profiles))
 
 load("Results/5sig.mcmc_samples_refit.Rdat")
 # signatures = retrieve_pars(sig_extraction,par="signatures")
 signatures = mcmc_samples_refit$data$signatures
 mcmc_samples_refit <- fit_signatures(counts = profiles,
                                      signatures = signatures,
                                      iter = 2000,
                                      warmup = 1000)
 plot_all(mcmc_samples_refit, out_path=paste("Results/5sigs_refitted_onto_WEs_by_donor",sep=""),
          exp_cex_names=0.9, exp_margin_bottom=14)
 
 exposures = retrieve_pars(mcmc_samples_refit, "exposures")
 exposures = exposures$mean
 write.table(signatures,file="Data/5sigs_refitted_onto_WEs_by_donor.signatures.tsv",sep="\t",quote=F,row.names=T,col.names=T)
 write.table(exposures, file="Data/5sigs_refitted_onto_WEs_by_donor.exposures.tsv", sep="\t",quote=F,row.names=T,col.names=T)

####################################################################################
# Recalculate exposures for each SN collapsing by tissue-donor
 profs = list.files("Data/TRISUBS",pattern="tsv")
 sample_names = gsub(".trint_subs.tsv","",profs)
 sample_names = gsub("\\.tsv","",profs)
 profiles = as.data.frame(matrix(nrow=length(profs),ncol=96))
 rownames(profiles) = sample_names
 for(i in c(1:length(profs))) {
 	prof = profs[i]
 	sample_name = sample_names[i]
 	profile = read.table(paste("Data/TRISUBS/",prof,sep=""),sep="\t",row.names=1,header=T)
 	colnames(profiles) = rownames(profile)
 	profiles[sample_name,] = profile[,"trint_onto_genome"]
 }
 profiles = profiles[grep("878",rownames(profiles),invert=T),]
 profiles = profiles[grep("900_BL_.._[BD]",rownames(profiles),invert=T),]
 profiles = profiles[grep("SN",rownames(profiles)),]
 
 donors  = sapply(rownames(profiles), function(x) unlist(strsplit(x,"_"))[1])
 tissues = sapply(rownames(profiles), function(x) unlist(strsplit(x,"_"))[2])
 donor_tissues = unique(paste(donors,tissues,sep="_"))
 for(donor_tissue in donor_tissues) {
 	donor = unlist(strsplit(donor_tissue,"_"))[1]
 	tissue = unlist(strsplit(donor_tissue,"_"))[2]
 	rows = grep(tissue,rownames(profiles),value=T)
 	rows = grep(donor,rows,value=T)
 	cat(donor,tissue,":",rows,"\n")
 	profiles[paste("e",tissue,"_",donor,sep=""),] = apply(profiles[rows,],2,sum)
 }
 profiles = profiles[grep("^e",rownames(profiles)),]
 profiles = profiles[sort(rownames(profiles)),]
 rownames(profiles) = gsub("e","",rownames(profiles))
 
 load("Data/5sig.mcmc_samples_refit.Rdat")
 # signatures = retrieve_pars(sig_extraction,par="signatures")
 signatures = mcmc_samples_refit$data$signatures
 mcmc_samples_refit <- fit_signatures(counts = profiles,
                                      signatures = signatures,
                                      iter = 2000,
                                      warmup = 1000)
 plot_all(mcmc_samples_refit, out_path=paste("Results/5sigs_refitted_onto_SNs_by_donor",sep=""),
          exp_cex_names=0.9, exp_margin_bottom=14)
 
 exposures = retrieve_pars(mcmc_samples_refit, "exposures")
 exposures = exposures$mean
 write.table(signatures,file="Data/5sigs_refitted_onto_SNs_by_donor.signatures.tsv",sep="\t",quote=F,row.names=T,col.names=T)
 write.table(exposures, file="Data/5sigs_refitted_onto_SNs_by_donor.exposures.tsv", sep="\t",quote=F,row.names=T,col.names=T)

# The figure of exposure per tissue-donor for WEs and SNs was prepared directly using
# sigfit's PDF output.

##########################################################################################
# Cosine similarities vs COSMIC:
 colnames(sigs) = gsub("\\.",">",colnames(sigs))
 result = as.data.frame(matrix(nrow=nrow(sigs),ncol=nrow(cosmic_signatures_v3.2)))
 rownames(result) = rownames(sigs)
 colnames(result) = rownames(cosmic_signatures_v3.2)
 for(i in c(1:nrow(sigs))) {
 	for(j in c(1:nrow(cosmic_signatures_v3.2))) {
 		cosine_ = lsa::cosine(as.vector(as.matrix(sigs[i,])),as.vector(as.matrix(cosmic_signatures_v3.2[j,])))
 		cat(rownames(sigs)[i],rownames(cosmic_signatures_v3.2)[j],cosine_,"\n",sep="\t")
 		result[rownames(sigs)[i],rownames(cosmic_signatures_v3.2)[j]] = cosine_
 	}
 } 
 for(sig in rownames(sigs)) {
 	cat(sig,"\n")
 	vec = as.vector(as.matrix(result[sig,]))
 	names(vec) = colnames(result)
 	print(sort(vec,decreasing=T)[1:5])
 }

# Double signature - cosmic cosine similarities:
 x1 = seq(0.0,1,0.02)
 for(i in c(1:nrow(sigs))) {
 	for(j1 in c(1:nrow(cosmic_signatures_v3.2))) {
 		for(j2 in c(1:nrow(cosmic_signatures_v3.2))) {
 			if(j2 <= j1) {
 				next
 			}
 			# grid search:
 			best_cosine = 0
 			contribution_1 = 0
 			for(iter_ in c(1:length(x1))) {
 				new_sig = x1[iter_]*as.vector(as.matrix(cosmic_signatures_v3.2[j1,])) + (1-x1[iter_])*as.vector(as.matrix(cosmic_signatures_v3.2[j2,]))
 				cosine_ = lsa::cosine(as.vector(as.matrix(sigs[i,])),new_sig)
 				if(cosine_ > best_cosine) {
 					best_cosine = cosine_
 					contribution_1 = x1[iter_]
 				}
 			}
 			if(best_cosine > 0.9) {
 				cat(best_cosine,rownames(sigs)[i],"vs",rownames(cosmic_signatures_v3.2)[j1],"*",contribution_1,"+",rownames(cosmic_signatures_v3.2)[j2],"*",(1-contribution_1),"\n")
 			}			
 		}
 	}
 }


##########################################################################################
# Log unbiased VAFS plot - SN vs WE:
 ann$mut_id = paste(ann$chr,ann$pos,ann$ref,ann$mut,sep=":")
 ann = ann[!duplicated(ann$mut_id),]
 rownames(ann) = ann$mut_id
 uvafs$gene = ann[uvafs$mut_id,"gene"]
 uvafs$impact = ann[uvafs$mut_id,"impact"]
 uvafs$aachange = ann[uvafs$mut_id,"aachange"]
 
 signif_genes = list()
 for(tissue in c("SK","BM","OE","T","BL","U")) {
 	sel = dds[[tissue]]$sel_cv
 	these = sel[which(sel$qglobal_cv<0.01),"gene_name"]
 	signif_genes[[tissue]] = these
 }
 
 uvafs$ref_sn = uvafs$cov_sn-uvafs$alt_sn
 uvafs$ref_we = uvafs$cov_we-uvafs$alt_we
 uvafs = uvafs[!is.na(uvafs$uvaf_sn),]
 uvafs = uvafs[!is.na(uvafs$uvaf_we),]

 # Calculate fisher's test pvalues
 uvafs$fishers_pval = apply(uvafs, 1, 
       function(x) {
           tbl <- matrix(as.numeric(x[c("alt_sn","ref_sn","alt_we","ref_we")]), ncol=2, byrow=T)
           fisher.test(tbl, alternative="two.sided")$p.value
       })
 # Then calculate q-values
 uvafs$fishers_qval = p.adjust(uvafs$fishers_pval,method="BH")


# VAFs per tissue:
pdf("Results/uVAFS_logscale.perTissue1000.v2-nofisher.pdf",height=3,width=17)
par(mfrow=c(1,6))
for(tissue in c("SK","BM","OE","T","BL","U")) {
	uvafs_td = uvafs[grep(tissue,uvafs$sn),]
	uvafs_td = uvafs_td[complete.cases(uvafs_td[,c("uvaf_sn","uvaf_we")]),]
	colors = vector()
	#colors[signif_genes[[tissue]][1:3]] = c("darkcyan","darkorange","firebrick") #rainbow(length(signif_genes[[tissue]]))
	library(RColorBrewer)
	colors[signif_genes[[tissue]]] = colours = brewer.pal(length(signif_genes[[tissue]]), "Spectral")	
	#rgb(.7,.3,.4,.5) #rainbow(length(signif_genes[[tissue]]))
	uvafs_td[,"uvaf_sn"] = pmax(uvafs_td[,"uvaf_sn"], 1e-4)
	uvafs_td[,"uvaf_we"] = pmax(uvafs_td[,"uvaf_we"], 1e-4)
	# uvafs_td = uvafs_td[which(uvafs_td$uvaf_sn > 0.01 | uvafs_td$uvaf_we > 0.01),]
	correl_ = cor(uvafs_td[,"uvaf_sn"],uvafs_td[,"uvaf_we"])
	cat(tissue,correl_,"\n")
	plot(uvafs_td[,"uvaf_sn"],uvafs_td[,"uvaf_we"],log="xy",col=rgb(0,0,0,0.1),pch=20,xlab="uVAF SN",ylab="uVAF WE",main=tissue,asp = 1, ylim=c(1e-4,0.5), xlim=c(1e-4,0.5), las=1)
	uvafs_td = uvafs_td[which(uvafs_td$gene %in% names(colors) & uvafs_td$impact != "Synonymous"),]
	for(gene in names(colors)) {
		points(uvafs_td[which(uvafs_td$gene == gene),"uvaf_sn"],uvafs_td[which(uvafs_td$gene == gene),"uvaf_we"],pch=20,col=colors[gene])
	}
	#points(uvafs_td[which(uvafs_td$fishers_qval<0.01),"uvaf_sn"],uvafs_td[which(uvafs_td$fishers_qval<0.01),"uvaf_we"],pch=4,col="black")
	if(tissue != "U") {
		legend("topleft",legend=names(colors),col=colors,pch=15,cex=.6)
	}
	abline(coef=c(0,1),col="darkgray",lty=2)
}
dev.off()


##########################################################################################
# Burdens for the long-term longitudinal study:
 bur_ = burdens[grep("900_BL_.._B_m",burdens$sample),] 
 bur_$replicate = substr(bur_$sample,17,17)
 bur_$timepoint = substr(bur_$sample,8,15)
  
 # Make a more compact and nicer plot - FINAL version
 colors = vector()
 colors[c("1","2","3","4")] = c("darkcyan","orange","firebrick","darkgrey")
 plot(NULL,NULL,xlim=c(0,20),ylim=c(0,max(bur_$burden_uci)),xaxt="n",xlab="",ylab="Burden (subs/bp)",las=2)
 #abline(v=c(6,12,17),col="gray",lty=1)
 abline(h=mean(bur_$burden_uci),col="gray",lty=1)
 x_ = 0
 sns = bur_[grep("_SN_",bur_$sample),]
 wes = bur_[grep("_WE_",bur_$sample),]
 for(replicate_ in c("1","2","3","4")) {
 	sns_ = sns[which(sns$replicate == replicate_),]
 	we_  = wes[which(wes$replicate == replicate_),]
 	segments(x_+1:4,sns_$burden_lci,x_+1:4,sns_$burden_uci,col="gray")
 	points(x=x_+1:4,y=sns_$burden,pch=20,col=colors[sns_$replicate])
 	lines(x=x_+1:4,y=sns_$burden,col=colors[sns_$replicate])
 	if(replicate_ != "3") {
 		segments(x_+4.2,we_$burden_lci,x_+4.2,we_$burden_uci,col="gray")
 		points(x=x_+4.2,y=we_$burden,pch=15,col=colors[sns_$replicate],cex=0.7)
 	}
 	x_ = x_ + 5
 	cat(replicate_,x_,"\n")
 	abline(v=x_,col="gray")
 }
 axis(side=1,at=c(1:4,6:9,11:14,16:19),labels=rep(c(2,4,6,8),4),cex.axis=.5)
 
 
#########
library(lme4)
b = bur_
b$time = as.numeric(substr(b$timepoint,nchar(b$timepoint),nchar(b$timepoint)))

model = glm(b$burden ~ b$replicate + b$time)
summary(model) # Show estimates
print(confint(model)) # Show CI95%

# with mixed effects
model_full <- lmer(burden ~ time + (1 | replicate), data = b, REML = FALSE)
model_null <- lmer(burden ~ 1 + (1 | replicate), data = b, REML = FALSE)
anova(model_null, model_full)

