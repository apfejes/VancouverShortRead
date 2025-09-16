package src.projects.MutationAnalysis.objects;

import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.BAMBrowser;
import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * 
 * @author alirezak
 * @version 1.0
 *
 */

public class VariationAlignmentRecord{
	

	private static final int MIN_OBS_MAP_QUAL = 50;
	private static final int MIN_OBS_BASE_QUAL = 5;
	

	
	private VariationRecord variation;
	private int coverage;
	private int variationObsCount;
	private int goodReads;
	private int goodVariationObsCount;
	private int obsMappingQuality; //maximum mapping quality of the mapped reads that support the variation
	private int obsBaseQuality; 	//maximum base quality of the mapped reads that support the variation
	private int readsWithIndel;
	private AlignmentRecord alignments = null;
	private int minObsMappingQuality = MIN_OBS_MAP_QUAL;
	private int minObsBaseQuality = MIN_OBS_BASE_QUAL;
	
	public VariationAlignmentRecord (VariationRecord variation, int coverage, int variationObsCount, 
			int goodReads,
			int goodVariationObsCount,
			int obsMappingQuality, int obsBaseQuality,
			AlignmentRecord alignments, 
			int minBaseQuality, int minMappingQuality, int readsWithIndels) {
		
		this.variation = variation;
		this.coverage = coverage;
		this.variationObsCount = variationObsCount;
		this.goodReads = goodReads;
		this.goodVariationObsCount = goodVariationObsCount;
		this.obsMappingQuality = obsMappingQuality;
		this.obsBaseQuality = obsBaseQuality;
		this.alignments = alignments;
		this.minObsBaseQuality = minBaseQuality;
		this.minObsMappingQuality = minMappingQuality;
		this.readsWithIndel = readsWithIndels;
		
		if ( (coverage < 0 || variationObsCount < 0 || obsMappingQuality < 0 || obsBaseQuality < 0) 
				&& alignments != null && variation != null) {
			computeVariationMappingInfo();
		}

	}
	
	private void computeVariationMappingInfo() {
		if (variation.getType() == VariationRecord.INDEL_CLASS_INSERTION || 
				variation.getType() == VariationRecord.INDEL_CLASS_DELETION ) {
			computeIndelMappingInfo();
		} else {
			computeSNP_MappingInfo();
		}
	}

	private void computeIndelMappingInfo() {
		
		
		Tuple <Integer, Integer> se = getVariationStartEnd();
		int indelStart = se.get_first();
		int indelEnd = se.get_second();
		
		variationObsCount = 0;
		coverage = 0;
		goodVariationObsCount = 0;
		goodReads = 0;

		obsMappingQuality = 0;
		obsBaseQuality = 0;
		int bestProduct = 0;

		int i = 0;
		for (String read:alignments.getAlignments()){
			boolean isVariation = false;
			boolean isCovering = false;
			for (int j=indelStart; j<=indelEnd; j++){
				if (read.charAt(j) == BAMBrowser.EMPTY_MARKER){
					break;
				}
				isCovering = true;
				if (read.charAt(j) != alignments.getRerence().charAt(j) && 
						(alignments.getRerence().charAt(indelEnd) == BAMBrowser.INS_MARKER ||
								read.charAt(j) == BAMBrowser.DEL_MARKER) ){
					isVariation = true;
					break;
				}

			}
			if (isCovering) {
				coverage ++;
				if (alignments.getMappingQuality().get(i) >= minObsMappingQuality && 
						alignments.getBaseQuality().get(i) >= minObsBaseQuality){
					goodReads ++;
				}

			}
			if (isVariation){
				variationObsCount ++;
				if (alignments.getMappingQuality().get(i) >= minObsMappingQuality && 
						alignments.getBaseQuality().get(i) >= minObsBaseQuality){
					variationObsCount ++;
				}

				int pr = combinedMappingBaseScore(alignments.getMappingQuality().get(i), alignments.getBaseQuality().get(i));
				if (bestProduct < pr){
					bestProduct = pr;
					obsMappingQuality = alignments.getMappingQuality().get(i);				
					obsBaseQuality = alignments.getBaseQuality().get(i);
				}
			}
			i++;
		}
	}

	public static int combinedMappingBaseScore (int mappingScore, int baseScore){
		if (baseScore >= MIN_OBS_MAP_QUAL){
			return mappingScore;
		} 
		return 0;
	}
	
	private void computeSNP_MappingInfo() {
		if (alignments == null || alignments.getAlignments() == null) {
			return;
		}
		
		int snpPos = getVariationStartEnd().get_first();
		variationObsCount = 0;
		coverage = 0;
		goodVariationObsCount = 0;
		goodReads = 0;

		int i = 0;
		obsMappingQuality = 0;
		obsBaseQuality = 0;
		int bestProduct = 0;
		for (String read:alignments.getAlignments()){
			if (snpPos >= read.length() || read.charAt(snpPos) == BAMBrowser.EMPTY_MARKER){
				i++;
				continue;
			}
			coverage ++;
			if (alignments.getHasIndels().get(i)){
				readsWithIndel ++;
			}
			if (alignments.getMappingQuality().get(i) >= minObsMappingQuality && 
					alignments.getBaseQuality().get(i) >= minObsBaseQuality && !alignments.getHasIndels().get(i)){
				goodReads ++;
			}

			if (read.charAt(snpPos) == variation.getObs().charAt(0) ){
				variationObsCount ++;
				if (alignments.getMappingQuality().get(i) >= minObsMappingQuality && 
						alignments.getBaseQuality().get(i) >= minObsBaseQuality && !alignments.getHasIndels().get(i)){
					goodVariationObsCount ++;
				}
				int pr = combinedMappingBaseScore(alignments.getMappingQuality().get(i), alignments.getBaseQuality().get(i));
				if (bestProduct < pr){
					bestProduct = pr;
					obsMappingQuality = alignments.getMappingQuality().get(i);				
					obsBaseQuality = alignments.getBaseQuality().get(i);
				}
			}
			i++;
		}
	}

	Tuple <Integer, Integer> getVariationStartEnd(){
		int start = 0, end = 0;
		String reference = alignments.getRerence();
		if (variation.getType() == VariationRecord.SNP_CLASS){
			start = end = getVariationPosInRerence(reference, 
					variation.getStart() - 
					alignments.getStart(), true);

		} else 	if (variation.getType() == VariationRecord.INDEL_CLASS_INSERTION){
			start = getVariationPosInRerence(reference, 
					variation.getStart() - 
					alignments.getStart(), false);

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
					variation.getStart() - 
					alignments.getStart(), true);

			end = getVariationPosInRerence(reference, 
					variation.getEnd() - 
					alignments.getStart(), true);
		}

		return new Tuple <Integer, Integer> (start, end);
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

	public static final String header() {
		return ("coverage" + "\t" + 
				"variationObsCount" + "\t" + 
				"good_coverage" + "\t" + 
				"good_variationObsCount" + "\t" +
				"obsQuality"); 
	}
	
	public String toString() {
		return ("cov:"+coverage + "  var:" + 
				variationObsCount +
				"  good_cov:"+goodReads+ "  good_var:" + 
				goodVariationObsCount + "  map_qual:" +
				obsMappingQuality + "  base_qual:" + 
				obsBaseQuality ); 
	}
	
	public VariationRecord getVariation() {return variation;}
	public int getCoverage() {return coverage;}
	public int getVariationObsCount() {return variationObsCount;}
	public int getGoodReads() {return goodReads;}
	public int getGoodVariationObsCount() {return goodVariationObsCount;}
	public int getObsMappingQuality() {return obsMappingQuality;}
	public int getObsBaseQuality() {return obsBaseQuality;}
	
	public AlignmentRecord getAlignmentRecords() 
			{ return alignments;}

	public int getReadsWithIndel() {
		return readsWithIndel;
	}

}


