package src.projects.MutationAnalysis.objects;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class VariationObsRecord {
	private int coverage;
	private int varObsCount;
	private int goodReads;
	private int goodVarObsCount;
	private int readsWithIndel;
	private int maxVarObsMappingQual;
	private int maxVarObsBaseQual;
	
	public VariationObsRecord (int coverage, int varObsCount, int goodReads, int goodVarObsCount, int readsWithIndel,
			int maxVarObsMappingQual, int maxVarObsBaseQual){
		this.coverage = coverage;
		this.varObsCount = varObsCount;
		this.goodReads = goodReads;
		this.goodVarObsCount = goodVarObsCount;
		this.readsWithIndel = readsWithIndel;
		this.maxVarObsMappingQual = maxVarObsMappingQual;
		this.maxVarObsBaseQual = maxVarObsBaseQual;
	}
	
	public int getCoverage (){
		return coverage;
	}
	public int getVarObsCount(){
		return varObsCount;
	}
	public int getGoodReads(){
		return goodReads;
	}
	public int getGoodVarObsCount(){
		return goodVarObsCount;
	}
	public int getReadsWithIndel(){
		return readsWithIndel;
	}

	
	public int getMaxVarObsMappingQual(){
		return maxVarObsMappingQual;
	}
	public int getMaxVarObsBaseQual(){
		return maxVarObsBaseQual;
	}
	
	public String toString(){
		return "good_var_obs/good_reads:" + goodVarObsCount + "/" + goodReads + 
				"\tvar_obs/coverage:" + varObsCount + "/" + coverage + "\treads_with_indel:" + readsWithIndel + "\tmax_mapping_qual:"+
				maxVarObsMappingQual + "\tmax_base_qual:" + maxVarObsBaseQual;
	}
}
