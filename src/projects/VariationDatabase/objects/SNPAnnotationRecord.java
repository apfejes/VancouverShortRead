package src.projects.VariationDatabase.objects;

import java.util.ArrayList;

/**
 * 
 * @author alirezak
 * @param cancerCount : number of cancer libraries that the current SNP exists in
 * @param normalCount : number of normal libraries that the current SNP exists in
 * @param dbsnpId : dbsnpIds 
 * @param regionType : intron, exon, intragenic
 * @param synonymous : in frame, out frame
 * @param geneIds : gene ids that the current SNP exists in
 * @param exonIds : gene ids that the current SNP exists in
 * 
 * @version
 */

public class SNPAnnotationRecord{

	public static final char INTRON = 'I';
	public static final char EXON = 'E';
	public static final char INTRAGENTIC = 'N';

	private char regionType;
	private boolean synonymous;
	private ArrayList<String> geneIds = null;
	private ArrayList<String> exonIds = null;
	private ArrayList<String> transcriptIds = null;
	private ArrayList <Boolean> transcriptsSynTag = null;
	

	public SNPAnnotationRecord (char regionType, boolean synonymous, 
			ArrayList<String> geneIds, ArrayList<String> exonIds, ArrayList<String> transIds, ArrayList <Boolean> transTags) {
		this.regionType = regionType;
		this.synonymous = synonymous;
		// ESCA-JAVA0256:
		this.geneIds = geneIds; 
		// ESCA-JAVA0256:
		this.exonIds = exonIds;
		// ESCA-JAVA0256:
		this.transcriptIds = transIds;
		// ESCA-JAVA0256:
		this.transcriptsSynTag = transTags;
	}

	
	public static final String header() {
		return ("region_type" + "\t" + 
				"synonymous_info" 
				); 
	}
	
	public String toString() {
		String sn="", type = "";
		
		if (synonymous) {
			sn = "synonymous";
		} else {
			sn  = "non_synonymous";
		}
		if (regionType == INTRON) {
			type = "intron";
			sn = "na"; //synonymous is not defined for intron snps
		} else if (regionType == EXON) {
			type = "exon";
		}
		else {
			type = "intragenic";
			sn = "na"; //synonymous is not defined for intron snps
		}
		return (type + "\t" + sn); 
	}
	
	public char getRegionType() {return regionType;};
	public boolean getSynonymous() {return synonymous;};
	public ArrayList<String> getGeneIds() {// ESCA-JAVA0259:
	return geneIds;};
	public ArrayList<String> getExonIds() {return exonIds;};
	public ArrayList<String> getTranscriptIds() {// ESCA-JAVA0259:
	return transcriptIds;};
	public ArrayList<Boolean> getTranscriptSynTags() {// ESCA-JAVA0259:
	return transcriptsSynTag;};
	
	public void setRegionType(char t) {regionType = t;};
	public void setSynonymous(boolean b) {synonymous = b;};
	public void setGeneIds(ArrayList<String> a) {geneIds = a;};
	public void setExonIds(ArrayList<String> a) {exonIds = a;};
	public void setTranscriptIds(ArrayList<String> a) {transcriptIds = a;};
	public void setTranscriptSynTags(ArrayList<Boolean> a) {transcriptsSynTag = a;};
	
}


