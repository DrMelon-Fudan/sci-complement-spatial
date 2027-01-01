# Re-extract map fields from the corrected analysis object. Run in the code root.
z=readRDS("tables/r6/linked_tmp.rds")
z=z[z$section %in% c("105_A_7days_1","105_A_2months_1","GSM5850303_1","GSM5850305_1"),c("barcode","section","group","zone","target","ast","glia","dist","Pan")]
stopifnot(length(unique(z$section))==4,!anyDuplicated(z$barcode))
write.table(z,file=commandArgs(TRUE)[1],sep="\t",row.names=FALSE,quote=FALSE)
