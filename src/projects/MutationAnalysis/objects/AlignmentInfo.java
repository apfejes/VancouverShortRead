package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;

import src.lib.objects.Triplet;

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

public class AlignmentInfo{
	private int tumorCover;
	private int normalCover;
	private int tumorObs;
	private int normalObs;
	private double score;
	private double obsQualityTumor;
	private double obsQualityNormal;
	
	/**
	 * format: 
	 * ArrayList<String>: List of aligned reads.
	 * ArrayList<Integer>: List of mapping quality values
	 * ArrayList<ArrayList<Integer>>: List of base quality values 
	 * 
	 */
	private Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> tumorAlignments = null;
	private Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> normalAlignments = null;
	
	public AlignmentInfo (int tumorCov, int normalCov, int tumorObs, int normalObs, 
			double obsQualTumor, double obsQualNormal, double score, 
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> tumorAlign, 
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> normalAlign) {
		this.tumorCover = tumorCov;
		this.normalCover = normalCov;
		this.tumorObs = tumorObs;
		this.normalObs = normalObs;
		this.obsQualityTumor = obsQualTumor;
		this.obsQualityNormal = obsQualNormal;
		this.score = score;
		this.tumorAlignments = tumorAlign;
		this.normalAlignments = normalAlign;

	}
	
	public static final String header() {
		return ("tumor_coverage" + "\t" + 
				"normal_coverage" + "\t" + 
				"obs_in_tumor" + "\t" + 
				"obs_in_normal" + "\t" + 
				"obs_quality_in_tumor" + "\t" + 
				"obs_quality_in_normal" + "\t" + 
				"somatic_score"); 
		
	}
	
	public String toString() {
		return (tumorCover + "\t" + 
				normalCover + "\t" + 
				tumorObs + "\t" + 
				normalObs + "\t" + 
				(int) obsQualityTumor + "\t" + 
				(int) obsQualityNormal + "\t" + 
				(int) score); 
	}
	
	public int getTumorCover() {return tumorCover;}
	public int getNormalCover() {return normalCover;}
	public int getTumorObs() {return tumorObs;}
	public int getNormalObs() {return normalObs;}
	public double getObsQualityTumor() {return obsQualityTumor;}
	public double getObsQualityNormal() {return obsQualityNormal;}
	public double getScore() { return score;}
	public Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> getTumorAlignments() 
			{ return tumorAlignments;}
	public Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> getNormalAlignments() 
			{ return normalAlignments;}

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

		//computing the maximum alignment length
		int maxTumorLen = -1, tumorSize = 0, normalSize = 0;
		if (getTumorAlignments() != null){
			for (String s:getTumorAlignments().get_first()){
				maxTumorLen  = maxTumorLen < s.length() ? s.length():maxTumorLen;	
			}
			tumorSize = getTumorAlignments().get_first().size();
		}
		int maxNormalLen = -1;
		if (getNormalAlignments() != null){
			for (String s:getNormalAlignments().get_first()){
				maxNormalLen   = maxNormalLen < s.length() ? s.length():maxNormalLen ;	
			}
			normalSize = getNormalAlignments().get_first().size();
		}
		//need to pad the end of tumor alignments to make the normal reads align correctly (since they come after tumor alignments)
		int l = tumorSize > normalSize ? tumorSize:normalSize;
		for (int i=0; i<l; i++) {
			String line = "";
			if (tumorSize > 0) {
				if (i < getTumorAlignments().get_first().size()){
					line = getTumorAlignments().get_first().get(i);
					//padding the end of the line
					for (int j=line.length(); j<maxTumorLen; j++) {
						line += " ";
					}
					line += " "+getTumorAlignments().get_second().get(i);

				}
				//padding again to compensate for the difference in the number of the digits insert 
				//(we assume mapping quality is less than 100 i.e two digits is added at most)
				for (int j=line.length(); j<maxTumorLen+5; j++) {
					line += " ";
				}

			} else {
				line  = "-";
			}


			if (normalSize > 0) {
				int lastLen = line.length();
				if (i < getNormalAlignments().get_first().size()){
					line += "      ";
					lastLen = line.length();
					line += getNormalAlignments().get_first().get(i);
					//padding the end of the line
					for (int j=line.length()-lastLen; j<maxNormalLen; j++) {
						line += " ";
					}
					line += " "+getNormalAlignments().get_second().get(i);
				}
				//padding again to compensate for the difference in the number of the digits insert 
				//(we assume mapping quality is less than 100 i.e two digits is added at most)
				for (int j=line.length()-lastLen; j<maxNormalLen+5; j++) {
					line += " ";
				}

			} else {
				line += "     -";
			}
			alignments.add(line);
		}
		return alignments;
	}

}


