package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;

import src.projects.Utilities.Utils;

/**
 * 
 * @author alirezak
 * @param tumorCover: the coverage in the tumor alignment file
 * @param normalCover: the coverage in the normal alignment file
 * @param tumorObs: the number of observed reads that supports the variation in the tumor
 * @param normalObs: the number of observed reads that supports the variation in the normal
 * @param obsQualityTumor: average quality of the observed reads that supports the variation in the tumor
 * @param obsQualityNormal: average quality of the observed reads that supports the variation in the normal
 * @param score: the somacity score
 * @param normalAlignments
 * @param tumorAlignments
 * @version 1.0
 */

public class TumorControlAlignmentRecord{
	private static final int QUALITY_WIDTH = 3;
	private VariationAlignmentRecord tumorAlignmentRecord;
	private VariationAlignmentRecord controlAlignmentRecord;
	private double score;
	
	public TumorControlAlignmentRecord (VariationAlignmentRecord tumorAlignmentRecord, 
			VariationAlignmentRecord controlAlignmentRecord, double score) {
		this.tumorAlignmentRecord = tumorAlignmentRecord;
		this.controlAlignmentRecord = controlAlignmentRecord;
		this.score = score;
	}
	
	public static final String header() {
		return "tumor_info:" + VariationAlignmentRecord.header() + 
				"\tcontrol_info:" + VariationAlignmentRecord.header() + 
				"\tsomaticity_score";		
	}
	
	public String toString() {
		return ( "tumor:"+tumorAlignmentRecord.toString() + 
				"\t" + "control:" + controlAlignmentRecord.toString() + 
				"\t" + (int) score); 
	}
	
	public VariationAlignmentRecord getTumorAlignmentRecord () { return tumorAlignmentRecord;}
	public VariationAlignmentRecord getControlAlignmentRecord () { return controlAlignmentRecord;}
	public double getScore() { return score;}
	
	

	/**
	 * this function returns the alignment contents (as well as the mapping quality for each alignment) of the
	 * tumor and normal records side by side in form of vector of strings
	 * e.g. 
	 * acc--cg--c	20		acgcg--c	30
	 *   cgc--ta-	10		 cttg   	30
	 *   		  
	 * @return
	 */
	public ArrayList<String> getAlignmentContents() {
		ArrayList<String> alignments = new ArrayList <String> ();		
		if (getTumorAlignmentRecord().getAlignmentRecords() == null || 
				getControlAlignmentRecord().getAlignmentRecords() == null ){
			return alignments;
		}
		int tumorCount = getTumorAlignmentRecord().getAlignmentRecords().getAlignments().size();
		int controlCount = getControlAlignmentRecord().getAlignmentRecords().getAlignments().size();
		
		String reference = getTumorAlignmentRecord().getAlignmentRecords().getRerence()+ "\t" + 
						Utils.repeatString(" ",  QUALITY_WIDTH) + 
						getControlAlignmentRecord().getAlignmentRecords().getRerence() + 
						Utils.repeatString(" ",  QUALITY_WIDTH);
		alignments.add(reference);
		
		for (int i=0; i < Utils.min2(tumorCount, controlCount);i++) {
			String al =  getTumorAlignmentRecord().getAlignmentRecords().getAlignments().get(i) +  //alignment sequence
						 Utils.intToFixedWidthString(getTumorAlignmentRecord().getAlignmentRecords().getMappingQuality().get(i),
								 QUALITY_WIDTH); //mapping quality

			al += "\t" + getControlAlignmentRecord().getAlignmentRecords().getAlignments().get(i) +  //alignment sequence
			 			Utils.intToFixedWidthString(getControlAlignmentRecord().getAlignmentRecords().getMappingQuality().get(i),
			 					QUALITY_WIDTH); //mapping quality
			alignments.add(al);
		}

		for (int i=Utils.min2(tumorCount, controlCount); i < tumorCount ;i++) {
			String al =  getTumorAlignmentRecord().getAlignmentRecords().getAlignments().get(i) +  //alignment sequence
			 			Utils.intToFixedWidthString(getTumorAlignmentRecord().getAlignmentRecords().getMappingQuality().get(i),
			 					QUALITY_WIDTH); //mapping quality

			al += "\t" + Utils.repeatString(" ", 
					getControlAlignmentRecord().getAlignmentRecords().getRerence().length() + QUALITY_WIDTH);
			alignments.add(al);
		}
		

		for (int i=Utils.min2(tumorCount, controlCount); i < controlCount ;i++) {
			String al = Utils.repeatString(" ", 
					getTumorAlignmentRecord().getAlignmentRecords().getRerence().length() + QUALITY_WIDTH);

			al += "\t" + getControlAlignmentRecord().getAlignmentRecords().getAlignments().get(i) + //alignment sequence
					Utils.intToFixedWidthString(getControlAlignmentRecord().getAlignmentRecords().getMappingQuality().get(i),
							QUALITY_WIDTH); //mapping quality

			alignments.add(al);
		}

		return alignments;
	}

}


