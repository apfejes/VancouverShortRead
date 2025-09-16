package src.projects.MutationAnalysis.objects;

import src.projects.VariationDatabase.objects.VariationRecord;


/**
 * 
 * @author alirezak
 * @version 1.0
 *
 */

public class VariationObservationRecord{
	/*
	private static final int MIN_OBS_MAP_QUAL = 30;
	private static final int MIN_OBS_BASE_QUAL = 20;

	private static int minObsMappingQuality = MIN_OBS_MAP_QUAL;
	private static int minObsBaseQuality = MIN_OBS_BASE_QUAL;
	*/
	private VariationRecord variation;
	private int coverage;
	private int variationObsCount;
	private int goodReads;
	private int goodVariationObsCount;
	private int obsMappingQuality; //maximum mapping quality of the mapped reads that support the variation
	private int obsBaseQuality; 	//maximum base quality of the mapped reads that support the variation
	
	public VariationObservationRecord (VariationRecord variation, int coverage, int variationObsCount, 
			int goodReads,
			int goodVariationObsCount,
			int obsMappingQuality, int obsBaseQuality) {
		
		this.variation = variation;
		this.coverage = coverage;
		this.variationObsCount = variationObsCount;
		this.goodReads = goodReads;
		this.goodVariationObsCount = goodVariationObsCount;
		this.obsMappingQuality = obsMappingQuality;
		this.obsBaseQuality = obsBaseQuality;

	}
	/*
	public static void setMinObsMappingQuality(int v){
		minObsMappingQuality = v;
	}
	
	public static void setMinObsBaseQuality(int v){
		minObsBaseQuality = v;
	}

	public static int getMinObsMappingQuality(){
		return minObsMappingQuality;
	}
	
	public static int getMinObsBaseQuality(){
		return minObsBaseQuality;
	}

	public static int combinedMappingBaseScore (int mappingScore, int baseScore){
		if (baseScore >= MIN_OBS_MAP_QUAL){
			return mappingScore;
		} 
		return 0;
		//return mappingScore * baseScore;
	}
	*/
	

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
	
}


