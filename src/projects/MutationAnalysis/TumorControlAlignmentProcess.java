package src.projects.MutationAnalysis;


import java.util.ArrayList;

import src.projects.MutationAnalysis.objects.AlignmentRecord;
import src.projects.MutationAnalysis.objects.TumorControlAlignmentRecord;
import src.projects.MutationAnalysis.objects.VariationAlignmentRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.VariationRecord;


/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class TumorControlAlignmentProcess {



	private static final int INTER_VARIATION_SPACE = 2;
	private static final int QUALITY_WIDTH = 4;
	private static final int INTER_READ_QUALITY_SPACE = 1;
	private static final int MAX_ALIGNMENT_OUTPUT = 500;


	private TumorControlAlignmentProcess(){

	}


	public static ArrayList <String> getAlignmentContents(VariationAlignmentRecord vr){
		if (vr == null ||  vr.getAlignmentRecords() == null ){
			return null;
		}
		ArrayList <String> res = new ArrayList <String> ();
		int start = -1, end = -1;
		String reference = vr.getAlignmentRecords().getRerence().toUpperCase();
		if (vr.getVariation().getType() == VariationRecord.SNP_CLASS){
			start = end = getVariationPosInRerence(reference, 
					vr.getVariation().getStart() - 
					vr.getAlignmentRecords().getStart(), true);

		} else 	if (vr.getVariation().getType() == VariationRecord.INDEL_CLASS_INSERTION){
			start = getVariationPosInRerence(reference, 
					vr.getVariation().getStart() - 
					vr.getAlignmentRecords().getStart(), false);

			for (; start < reference.length() && 
				reference.charAt(start) != BAMBrowser.INS_MARKER; start++){

			}

			end = start;

			for (; end < reference.length() && 
			reference.charAt(end) == BAMBrowser.INS_MARKER; end++){

			}
			end --;
		} else {

			start = getVariationPosInRerence(reference, 
					vr.getVariation().getStart() - 
					vr.getAlignmentRecords().getStart(), true);

			end = getVariationPosInRerence(reference, 
					vr.getVariation().getEnd() - 
					vr.getAlignmentRecords().getStart(), true);
		}
		end = Utils.min2(end, reference.length()-1);
		res.add(reference.substring(0, start) + 
				Utils.repeatString(" ", INTER_VARIATION_SPACE) + 
				reference.substring(start, end + 1) +
				Utils.repeatString(" ", INTER_VARIATION_SPACE) +
				reference.substring(end + 1, reference.length()) + 
				Utils.repeatString(" ", 2*QUALITY_WIDTH + 2*INTER_READ_QUALITY_SPACE) );
		int index = 0;
		for (String read:vr.getAlignmentRecords().getAlignments()){
			String s = "";
			read = read.toUpperCase();
			for (int i=0; i<read.length(); i++){
				if (i == start || i == end + 1){
					s += Utils.repeatString(" ", INTER_VARIATION_SPACE);
				}
				
				if (read.charAt(i) == reference.charAt(i)){
					s += String.valueOf(read.charAt(i)).toLowerCase();
				} else {
					if (read.charAt(i) == BAMBrowser.INS_MARKER){
						s += "-";
					} else {
						s += read.charAt(i);
					}
				}
			}
			s += Utils.repeatString(" ", INTER_READ_QUALITY_SPACE);
			s += Utils.intToFixedWidthString(vr.getAlignmentRecords().getMappingQuality().get(index), QUALITY_WIDTH);
			s += Utils.repeatString(" ", INTER_READ_QUALITY_SPACE);
			s += Utils.intToFixedWidthString(vr.getAlignmentRecords().getBaseQuality().get(index), QUALITY_WIDTH);
			index ++;
			res.add(s);
			if (res.size() >= MAX_ALIGNMENT_OUTPUT){
				break;
			}
		}
		return res;
	}

	//skip the insertions to get to the variation location in the reference
	private static int getVariationPosInRerence(String reference, int index, boolean skipLastInsMarker) {

		int i = 0, j= 0;
		for (; j<index && i < reference.length() ; i++){
			if (reference.charAt(i) != BAMBrowser.INS_MARKER) {
				// ESCA-JAVA0119:
				j ++;
			}
		}
		if (skipLastInsMarker){
			while (i < reference.length() && reference.charAt(i) == BAMBrowser.INS_MARKER){
				i++;
			}
		}
		return i;
	}

	public static VariationAlignmentRecord getAlignmentInfo (VariationRecord variation, 
			BAMBrowser browser, int alignmentWindow, int minBaseQuality, int minMappingQuality) {

		if (browser == null){
			return null;
		}

		int end = 0;
		int start = variation.getStart() - alignmentWindow;
		if (variation.getType() == VariationRecord.INDEL_CLASS_DELETION || 
				variation.getType() == VariationRecord.INDEL_CLASS_INSERTION){
			end = variation.getEnd() + alignmentWindow;

		} else {
			end = variation.getStart() + alignmentWindow;			
		}

		AlignmentRecord alignRecords = 
			browser.getAlignments(variation.getChr(), start, end, variation.getStart(), variation.getEnd());
		return new VariationAlignmentRecord (variation, -1, -1, -1, -1, -1, -1, alignRecords, minBaseQuality, minMappingQuality, -1);

	}

	/**
	 * 
	 * @param variation
	 * @param tumorBrowser
	 * @param controlBrowser
	 * @param alignmentWindow
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return AlignmentInfo
	 */

	public static TumorControlAlignmentRecord getAlignmentInfo (VariationRecord variation, 
			BAMBrowser tumorBrowser, BAMBrowser controlBrowser, int alignmentWindow, int minBaseQuality, int minMappingQuality) {

		int end = 0;
		int start = variation.getStart() - alignmentWindow;
		if (variation.getType() == VariationRecord.INDEL_CLASS_DELETION || 
				variation.getType() == VariationRecord.INDEL_CLASS_INSERTION){
			end = variation.getEnd() + alignmentWindow;

		} else {
			end = variation.getStart() + alignmentWindow;			
		}

		AlignmentRecord tumorRecords = 
			tumorBrowser.getAlignments(variation.getChr(), start, end, variation.getStart(), variation.getEnd());

		AlignmentRecord controlRecords = 
			controlBrowser.getAlignments(variation.getChr(), start, end, variation.getStart(), variation.getEnd());

		return processAlignmentRecords(variation, tumorRecords, controlRecords, minBaseQuality, minMappingQuality);		
	}



	private static TumorControlAlignmentRecord processAlignmentRecords(
			VariationRecord variation,
			AlignmentRecord tumorRecords,
			AlignmentRecord controlRecords,
			int minBaseQuality, int minMappingQuality) {

		VariationAlignmentRecord tumorInfo = new VariationAlignmentRecord (variation, -1, -1, -1, -1, -1, -1, tumorRecords, minBaseQuality, minMappingQuality, -1);
		VariationAlignmentRecord normalInfo = new VariationAlignmentRecord (variation, -1, -1, -1, -1, -1, -1, controlRecords, minBaseQuality, minMappingQuality, -1);

		double score = getSomaticityScore (
				tumorInfo.getCoverage(), 
				normalInfo.getCoverage(), 
				tumorInfo.getVariationObsCount(), 
				normalInfo.getVariationObsCount(), 
				tumorInfo.getObsMappingQuality(),
				normalInfo.getObsMappingQuality(),
				tumorInfo.getObsBaseQuality(),
				normalInfo.getObsBaseQuality());

		TumorControlAlignmentRecord a = new TumorControlAlignmentRecord (tumorInfo, normalInfo, score);

		return a;
	}


	// ESCA-JAVA0108:
	// ESCA-JAVA0173:
	/**
	 * A somacity score is high if normalCoverage and obsQualityTumor are high and normalObs and obsQualityNormal are low.
	 * @param tumorCover
	 * @param normalCover
	 * @param tumorObs
	 * @param normalObs
	 * @return
	 */
	private static double getSomaticityScore(int tumorCover, int normalCover,
			int tumorObs, int normalObs, 
			int obsMappingQualityTumor,
			int obsMappingQualityNormal,
			int obsBaseQualityTumor,
			int obsBaseQualityNormal
			) {

		return obsMappingQualityTumor;
	}


	public static String concatenateCancerControlAlignments(
			ArrayList<String> cancerAlignments, ArrayList<String> controlAlignments,
			int interCancerControlSpace) {
		
		String res = "";
		int maxCancerAlignLen = 0;
		if (cancerAlignments != null){
			for (String s:cancerAlignments){
				maxCancerAlignLen = Utils.max2(s.length(), maxCancerAlignLen);
			}
		}

		int cancerAlignSize = 0;
		if (cancerAlignments != null){
			cancerAlignSize = cancerAlignments.size();
		}
		int controlAlignSize = 0;
		if (controlAlignments != null){
			controlAlignSize = controlAlignments.size();
		}

		int i = 0;
		
		for (; i < Utils.min2(cancerAlignSize, controlAlignSize); i++){
			// ESCA-JAVA0285:
			res += cancerAlignments.get(i) + 
			Utils.repeatString(" ", maxCancerAlignLen - cancerAlignments.get(i).length()) + 
			Utils.repeatString(" ", interCancerControlSpace) + 
			controlAlignments.get(i) + "\n";
		}
		
		for (int j = i; j < cancerAlignSize; j++){
			res += cancerAlignments.get(j) + "\n";			
		}

		for (int j = i; j < controlAlignSize; j++){
			res += Utils.repeatString(" ", maxCancerAlignLen) + 
					Utils.repeatString(" ", interCancerControlSpace) + 
					controlAlignments.get(j) + "\n";
		}

		return res;
	}

}
