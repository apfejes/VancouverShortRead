package src.lib.objects;

import java.util.ArrayList;

/**
 * 
 * @author alirezak
 * @version 1.0
 * @param cancerCount : number of cancer libraries that the current indel exists in
 * @param normalCount : number of normal libraries that the current indel exists in
 * @param dbsnpId : dbsnpIds 
 * @param regionType : intron, exon, intragenic
 * @param inFrame : in frame, out frame
 * @param inBoundary : in exon boundary, internal
 * @param geneIds : gene ids that the current indel exists in
 * @param exonIds : gene ids that the current indel exists in
 */

public class IndelEnsAnnotationRecord{
	/** INTRON specified by constant character 'I'; */
	public static final char INTRON = 'I';
	/** EXON specified by constant character 'E'; */
	public static final char EXON = 'E';
	/** INTRAGENIC specified by constant character 'N'; */
	public static final char INTRAGENTIC = 'N';

	private char regionType;
	private boolean inFrame;
	private boolean inBoundary;
	private ArrayList<String> geneIds = null;
	private ArrayList<String> exonIds = null;
	
	

	public IndelEnsAnnotationRecord (char regionType, boolean inFrame, 
			boolean inBoundary,ArrayList<String> geneIds,ArrayList<String> exonIds) {
		this.regionType = regionType;
		this.inFrame = inFrame;
		this.inBoundary = inBoundary;
		// ESCA-JAVA0256:
		this.geneIds = geneIds; 
		// ESCA-JAVA0256:
		this.exonIds = exonIds;
	}

	
	public static final String header() {
		return ("region_type" + "\t" + 
				"frame_info" + "\t" + 
				"bounary_info"); 
	}
	
	public String toString() {
		String fr="", bn = "", type = "";
		
		if (exonIds == null) {
			fr = "na";
		}
		else if (inFrame) {
			fr = "in_frame";
		} else {
			fr  = "not_in_frame";
		}
		if (exonIds == null) {
			bn = "na";
		}
		else if (inBoundary) {
			bn = "in_boundary";
		} else {
			bn = "internal";
		}
		if (regionType == INTRON) {
			type = "intron";
		} else if (regionType == EXON) {
			type = "exon";
		}
		else {
			type = "intragenic";
		}
		return (type + "\t" + 
				fr+ "\t" + 
				bn); 
	}
	
	public char getRegionType() {return regionType;};
	public boolean getInFrame() {return inFrame;};
	public boolean getInBoundary() {return inBoundary;};
	public ArrayList<String> getGeneIds() {// ESCA-JAVA0259:
	return geneIds;};
	public ArrayList<String> getExonIds() {// ESCA-JAVA0259:
	return exonIds;};
	
	public void setRegionType(char t) {regionType = t;};
	public void setInFrame(boolean b) {inFrame = b;};
	public void setInBoundary(boolean b) {inBoundary = b;};
	public void setGeneIds(ArrayList<String> a) {geneIds = a;};
	public void setExonIds(ArrayList<String> a) {exonIds = a;};

}


