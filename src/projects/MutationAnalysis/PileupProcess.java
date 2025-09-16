package src.projects.MutationAnalysis;

import java.util.ArrayList;
import java.util.HashSet;

import src.lib.objects.IndelCoordinates;
import src.lib.objects.SNP;
import src.lib.objects.Triplet;
import src.projects.MutationAnalysis.objects.AlignmentInfo;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class PileupProcess {
	private PileupProcess () {}
	/**
	 * 
	 * @param i
	 * @param tumorPileUpBrowser
	 * @param controlPileUpBrowser
	 * @param alignmentWindow
	 * @return AlignmentInfo
	 */
	public static AlignmentInfo getAlignmentInfoIndels (IndelCoordinates i, 
			PileUpBrowser tumorPileUpBrowser, PileUpBrowser controlPileUpBrowser, int alignmentWindow) {
			
		Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> tumorRecords = 
		  tumorPileUpBrowser.getPileUpAlignment(i.getChromosome(), i.getStart() - alignmentWindow, i.getEnd() + alignmentWindow);
		tumorRecords = adjustHeader(tumorRecords, alignmentWindow, i.getEnd() - i.getStart() + 1);
		
		Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> controlRecords = 
		  controlPileUpBrowser.getPileUpAlignment(i.getChromosome(), i.getStart() - alignmentWindow, i.getEnd() + alignmentWindow);
		controlRecords = adjustHeader(controlRecords, alignmentWindow, i.getEnd() - i.getStart() + 1);
		
		return processPileupAlignmentRecordsIndel(i, tumorRecords, controlRecords, alignmentWindow);		
	}
	
	/**
	 * 
	 * @param s
	 * @return AlignmentInfo
	 * @param tumorPileUpBrowser
	 * @param controlPileUpBrowser
	 * @param alignmentWindow
	 */
	public static AlignmentInfo getAlignmentInfoSNP (SNP s, 
			PileUpBrowser tumorPileUpBrowser, PileUpBrowser controlPileUpBrowser, int alignmentWindow) {
			
		Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> tumorRecords = 
			tumorPileUpBrowser.getPileUpAlignment(s.get_chromosome(), s.get_position() - alignmentWindow, 
												  s.get_position() + alignmentWindow);
		tumorRecords = adjustHeader(tumorRecords, alignmentWindow, 1);
		
		Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> controlRecords = 
			controlPileUpBrowser.getPileUpAlignment(s.get_chromosome(), s.get_position() - alignmentWindow, 
												   s.get_position() + alignmentWindow);
		controlRecords = adjustHeader(controlRecords, alignmentWindow, 1);	
		return processPileupAlignmentRecordsSNP(s, tumorRecords, controlRecords, alignmentWindow);		
	}

	/**
	 * this function adds a string to the begging of the alignment record that indicates the range in which the 
	 * variation has occurred.
	 * @param alignRecords
	 * @param aw
	 * @param indelLength
	 * @return
	 */
	private static Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> adjustHeader(
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> alignRecords,
			int aw, int indelLength) {
		if (alignRecords == null) {
			return null;
		}
		String header="";
		String ref = alignRecords.get_first().get(0);
		int i = 0;
		for (int j=0; j < aw && i < ref.length();j++, i++){
			if (ref.charAt(i) == '-') {
				// ESCA-JAVA0119:
				j--;
			}
			header += " ";
		}
		header += "<";
		for (int j=0; j<indelLength-1 && i < ref.length();j++, i++){
			if (ref.charAt(i) == '-') {
				// ESCA-JAVA0119:
				j--;
			}
			header += " ";
		}
		header += ">";
		alignRecords.get_first().add(0, header);
		alignRecords.get_second().add(0, 0);
		alignRecords.get_third().add(0, new ArrayList<Integer> ());
		return alignRecords;
	}

	private static AlignmentInfo processPileupAlignmentRecordsIndel(
			IndelCoordinates indel,
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> tumorRecords,
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> normalRecords,
			int alignWin) {
		// processing normals
		AlignmentInfo tumorInfo = getCoverageInfoIndel(indel, tumorRecords, alignWin);
		AlignmentInfo normalInfo = getCoverageInfoIndel(indel, normalRecords, alignWin);
		double score = getSomaticityScore (
				 tumorInfo.getTumorCover(), 
				 normalInfo.getNormalCover(), 
				 tumorInfo.getTumorObs(), 
				 normalInfo.getNormalObs(), 
				 tumorInfo.getObsQualityTumor(),
				 tumorInfo.getObsQualityNormal());
		
		AlignmentInfo a = new AlignmentInfo (tumorInfo.getTumorCover(), 
											 normalInfo.getNormalCover(), 
											 tumorInfo.getTumorObs(), 
											 normalInfo.getNormalObs(), 
											 tumorInfo.getObsQualityTumor(),
											 normalInfo.getObsQualityNormal(),
											 score, 
											 tumorRecords, 
											 normalRecords);
			
		return a;
	}

	private static AlignmentInfo getCoverageInfoIndel(IndelCoordinates indel, 
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> pileUpRecords, int alignWin){
		if (pileUpRecords == null) {
			return new AlignmentInfo(0, 0, 0, 0, 0, 0, 0, null, null);
		}
		ArrayList <String> records = pileUpRecords.get_first();
		String tRef = records.get(1); //record(0) is the header. record(1) is the reference.
		int start = 0, count = 0;
		while (count < alignWin) {
			if (tRef.charAt(start) != '-') {
				count ++;
			}
			start++;
		}
		int end = start;

		if (indel.getType() == IndelCoordinates.INSERTION) {
			//in the case of insertion the inserted sequence is added after the indel location.
			if (tRef.charAt(start) != '-' && start < tRef.length()-1) {
				start++;
			}
			end = start;
			while (end < tRef.length() && tRef.charAt(end) == '-') {
				end ++;
			}
			end--;

		} else {
			/**
			 * in some cases a deletion and insertion occur adjacently in which case to find the 
			 * correct location of the deletion we must skip the insertion part if we are in it. 
			 */
			while (start < (tRef.length() - 1) && tRef.charAt(start) == '-') {
				start ++;
			}

			end = start;
			count = 0;
			while (count  < indel.getEnd() - indel.getStart() && end < tRef.length()-1) {
				count ++;
				end ++;
			}
		}
		
		HashSet <Integer> indelObs = new HashSet <Integer> ();
		HashSet <Integer> refObs = new HashSet <Integer> ();
		int iStart = start, iEnd = end;
		
		/**
		 * if the beneath two lines uncommented then any indel event that exists in the alignment  
		 * window (not necessarily the indel range) will be considered an indel supporting event.
		 */
		
		//start = 0;
		//end = tRef.length() - 1;
		for (int i = start; i<=end; i++) {
			if (tRef.charAt(i) == '0') {
				// no coverage at this position
				continue;
			}
			for (int j = 2; j<records.size(); j++) {
				String r = records.get(j);
				if (i > r.length() - 1) {
					//this is an ending read
					continue;
				}
				if (r.charAt(i) == '$' ) {
					continue;
				}
				if (tRef.charAt(i) == ' ' || r.charAt(i) == ' ' ) {
					continue;
				} else if (Character.toLowerCase(tRef.charAt(i)) == Character.toLowerCase(r.charAt(i))){
					if (i >= iStart && i <= iEnd){
						if (!refObs.contains(j) && !indelObs.contains(j)) {
							refObs.add(j);
						}
					}
				} else if (tRef.charAt(i) == '-' || r.charAt(i) == '*' ) {
					//if read j was previously observed as a reference supporting, remove it and add it as an indel supporting
					if (refObs.contains(j)) {
						refObs.remove(j);
					}
					if (!indelObs.contains(j)) {
						indelObs.add(j);
					}					
				} else {
					//what if the read base is neither reference nor an indel??? 
				}
			}
		}
		ArrayList <Integer> quals = pileUpRecords.get_second();
		int refObsCount = 0;
		int indelObsCount = 0;
		double indelQuality = 0;

		for (int i:indelObs) {
			indelQuality += quals.get(i);
		}
		if (indelObs.size() != 0) {
			indelQuality  /= indelObs.size();
		} else {
			indelQuality = 0; 
		}
		refObsCount  = refObs.size();
		indelObsCount = indelObs.size();
		int totalCov = refObsCount  + indelObsCount ;
		return new AlignmentInfo(totalCov, totalCov, indelObsCount, indelObsCount, indelQuality, indelQuality, 0, null, null);
		
	}


	private static AlignmentInfo processPileupAlignmentRecordsSNP(
			SNP s,
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> tumorRecords,
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> normalRecords,
			int alignWin) {
		// processing normals
		AlignmentInfo tumorInfo = getCoverageInfoSNP(s, tumorRecords, alignWin);
		AlignmentInfo normalInfo = getCoverageInfoSNP(s, normalRecords, alignWin);
		double score = getSomaticityScore (
				 tumorInfo.getTumorCover(), 
				 normalInfo.getNormalCover(), 
				 tumorInfo.getTumorObs(), 
				 normalInfo.getNormalObs(), 
				 tumorInfo.getObsQualityTumor(),
				 tumorInfo.getObsQualityNormal());
		
		AlignmentInfo a = new AlignmentInfo (tumorInfo.getTumorCover(), 
											 normalInfo.getNormalCover(), 
											 tumorInfo.getTumorObs(), 
											 normalInfo.getNormalObs(), 
											 tumorInfo.getObsQualityTumor(),
											 normalInfo.getObsQualityNormal(),
											 score, 
											 tumorRecords, 
											 normalRecords);
			
		return a;
	}

	private static AlignmentInfo getCoverageInfoSNP(SNP s, 
			Triplet<ArrayList<String>, ArrayList<Integer>, ArrayList<ArrayList<Integer>>> pileUpRecords, int alignWin){
		if (pileUpRecords == null) {
			return new AlignmentInfo(0, 0, 0, 0, 0, 0, 0, null, null);
		}
		/*
		if (s.getId() != 8385011) {
			return new AlignmentInfo(0, 0, 0, 0, 0, 0, 0);
		}
		*/
		ArrayList <String> records = pileUpRecords.get_first();
		String tRef = records.get(1); //record(0) is the header. record(1) is the reference.
		int snpLocation = 0;
		int c = 0;
		while (c < alignWin) {
			if (tRef.charAt(snpLocation) != '-') {
				c++;
			}
			snpLocation++;
		}
		char ref = Character.toLowerCase(tRef.charAt(snpLocation)); //the reference character at the snp location
		char alt = Character.toLowerCase(s.get_new_base());
		if (ref == '0') {
			// no coverage at the snp location
			return new AlignmentInfo(0, 0, 0, 0, 0, 0, 0, null, null);
		}
		int start = 0, count = 0;
		while (count <= alignWin) {
			if (tRef.charAt(start++) != '-') {
				count ++;
			}
		}
		
		ArrayList <Integer> SNPObs = new ArrayList <Integer> ();
		ArrayList <Integer> refObs = new ArrayList <Integer> ();
		for (int j = 2; j<records.size(); j++) {
			String r = records.get(j);
			if (snpLocation > r.length() - 1) {
				continue;
			}
			if (r.charAt(snpLocation) == '$'){
				//this is an ending read
				continue;
			}
			if (ref == Character.toLowerCase(r.charAt(snpLocation))){
					refObs.add(j);
			} else if (alt == Character.toLowerCase(r.charAt(snpLocation))) {
				//if read j was previously observed as a reference supporting, remove it and add it as an SNP supporting
					SNPObs.add(j);
					
			} else {
				//the base in neither reference nor snp
			}
		}
		
		ArrayList <Integer> quals = pileUpRecords.get_second();
		int refObsCount = 0;
		int SNPObsCount = 0;
		double SNPQuality = 0;

		for (int i:SNPObs) {
			SNPQuality += quals.get(i);
		}
		if (SNPObs.size() != 0) {
			SNPQuality  /= SNPObs.size();
		} else {
			SNPQuality = 0; 
		}
		refObsCount  = refObs.size();
		SNPObsCount = SNPObs.size();
		int totalCov = refObsCount  + SNPObsCount ;
		return new AlignmentInfo(totalCov, totalCov, SNPObsCount, SNPObsCount, SNPQuality, SNPQuality, 0, null, null);
		
	}

	// ESCA-JAVA0173:
	/**
	 * A somacity score is high if normalCoverage and obsQualityTumor are high and normalObs and obsQualityNormal are low.
	 * @param tumorCover
	 * @param normalCover
	 * @param tumorObs
	 * @param normalObs
	 * @param obsQualityTumor
	 * @param obsQualityNormal
	 * @return
	 */
	private static double getSomaticityScore(int tumorCover, int normalCover,
			int tumorObs, int normalObs, double obsQualityTumor,
			double obsQualityNormal) {
		//need to come up with the formula that compute a score based on the input values, for now it is just the obsQualityTumor
		return obsQualityTumor;
	}

}
