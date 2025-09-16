package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;

import src.projects.VariationDatabase.objects.LibraryInfo;
import src.projects.VariationDatabase.objects.VariationRecord;


/**
 * The unified information for a variation in a library and its matched ones.
 * Eg. the aligned read at the variation in the input library, and its matched libraries (normal and cancer). 
 * 
 * @author alirezak
 * @version 1.0
 */

public class VariationInLibraryRecord {
	private VariationRecord variation;
	private String libName;
	private ArrayList <String> matchedLibs;
	private VHDBAnnotationRecrod VHDB_annotation;
	private ArrayList <AnnotationSummary> externalAnnotations; //eg. gene_names
	private VariationObsRecord obsInTargetLib;
	private ArrayList <VariationObsRecord> obsInMatchedLibs;
	private ArrayList <String> alignments;
	private VERIFICATION_TYPE variationType = null;
	
	private static final int UNDECIDED = 1;
	private static final int NOT_SEEN = 2;
	private static final int SEEN = 3;
	private static final int SEEN_STRONG = 4;
	private static final int MIN_COVERAGE = 5;
	//minimum ratio of variation observation to coverage in order to call it a variation
	private static final double MIN_VAR_COVERAGE_RATIO = 0.3; 
	//minimum ratio of high quality variation observation to coverage in order to call it a variation
	private static final double MIN_GOOD_VAR_COVERAGE_RATIO = 0.2;
	private static final int MIN_GOOD_VAR_OBS = 3;
	private static final double MAX_INDEL_RATIO = 0.2; 
	

	public VariationInLibraryRecord(VariationRecord variation, String libName,
			ArrayList <String> matchedLibs,
			VHDBAnnotationRecrod VHDB_annotation,
			ArrayList <AnnotationSummary> externalAnnotations,
			VariationObsRecord obsInTargetLib,
			ArrayList <VariationObsRecord> obsInMatchedLibs, 
			ArrayList <String> alignments){

		this.variation = variation;
		this.libName = libName;
		// ESCA-JAVA0256:
		this.matchedLibs = matchedLibs;
		this.VHDB_annotation = VHDB_annotation;
		// ESCA-JAVA0256:
		this.externalAnnotations = externalAnnotations;
		this.obsInTargetLib = obsInTargetLib;
		// ESCA-JAVA0256:
		this.obsInMatchedLibs = obsInMatchedLibs;
		this.alignments = alignments;
	}

	public VariationRecord getVariation(){
		return variation;
	}

	public String getLibName(){
		return libName;
	}
	public ArrayList<String> getMatchedLibs(){
		// ESCA-JAVA0259:
		return matchedLibs;
	}
	public VHDBAnnotationRecrod getVHDB_annotation(){
		return VHDB_annotation;
	}
	public ArrayList <AnnotationSummary> getExternalAnnotations(){
		// ESCA-JAVA0259:
		return externalAnnotations;
	}
	public VariationObsRecord getObsInTargetLib(){
		return obsInTargetLib;
	}
	public ArrayList <VariationObsRecord> getObsInMatchedLibs(){
		// ESCA-JAVA0259:
		return obsInMatchedLibs;
	}
	public ArrayList<String> getAlignments(){
		// ESCA-JAVA0259:
		return alignments;
	}

	public String toString(){
		String res = "variation:" + variation.toString() + "\n";
		res += "lib:"+libName+"\tmatched_libs:";
		for (String l:matchedLibs){
			res += l+","; 
		}
		if (VHDB_annotation!=null){
			res += "\nvhdb_annotations:\n"+VHDB_annotation.toString();
		} else {
			res += "\nvhdb_annotations:\n";
		}
		res += "\nexternal_annotations:\n";
		if(externalAnnotations!=null){ 
			for (AnnotationSummary ar:externalAnnotations ){
				if (ar != null){
					res += "\t" + ar.toString()+"\n";
				}
			}
		}
		if (obsInTargetLib != null){
			res += "variation_obs_in_cancer_library:\n\tcancer_lib:" +libName + "\t" + obsInTargetLib.toString() + "\n";
		} else {
			res += "variation_obs_in_cancer_library:\n\tcancer_lib:" +libName + "\n";
		}

		res += "variation_obs_in_matched_library:\n";
		int i = 0;
		if (obsInMatchedLibs != null){
			for (VariationObsRecord vob:obsInMatchedLibs){
				if (vob != null){
					res += "\tmatched_lib:" + matchedLibs.get(i) + "\t" + vob.toString();
				} else {
					res += "\tmatched_lib:" + matchedLibs.get(i);
				}
				i++;
			}

		}
		res += "\nalignments:\n";
		if (alignments != null){
			for (String al:alignments){
				if (al != null){
					res += al+"\n"; 
				}
			}
		}
		return res;
	}


	private static int getState (VariationObsRecord vobs, boolean seenInCancer){
		
		double goodVarRatio = vobs.getGoodVarObsCount() / (double) vobs.getGoodReads();
		double varRatio = vobs.getVarObsCount() / (double) vobs.getCoverage();
		double indelRatio = vobs.getReadsWithIndel() /(double) vobs.getCoverage();
		if (vobs.getGoodReads () >= MIN_COVERAGE && (goodVarRatio >= MIN_GOOD_VAR_COVERAGE_RATIO && 
				vobs.getGoodVarObsCount() >= MIN_GOOD_VAR_OBS && varRatio >= MIN_GOOD_VAR_COVERAGE_RATIO && indelRatio < MAX_INDEL_RATIO)){
				return SEEN_STRONG;
		} else if (vobs.getCoverage() >= MIN_COVERAGE && 
				(vobs.getGoodVarObsCount() != 0 || varRatio >= MIN_VAR_COVERAGE_RATIO)){
			return SEEN;
		}
		
		if (vobs.getVarObsCount()!=0 && seenInCancer){
			return SEEN;
		}
		if (vobs.getVarObsCount()==0 && seenInCancer && vobs.getGoodReads() != 0){
			return NOT_SEEN;
		}

		if (vobs.getGoodReads() >= MIN_COVERAGE ){
			return NOT_SEEN;
		}
		
		return UNDECIDED;
	}
	
	public VERIFICATION_TYPE getVariationType(){
		
		if (variationType != null){
			return variationType;
		}
		
		int varStatInGenomeCancer = UNDECIDED; //i.e. no or low coverage.
		int varStatInTransCancer = UNDECIDED; //i.e. no or low coverage.
		int varStatInControl = UNDECIDED; //i.e. no or low coverage.
		
		
		int bestControlCoverage = -1;
		int bestCancerGenomeCoverage = -1;
		int bestCancerTransCoverage = -1;
		int state = UNDECIDED;
		if (obsInTargetLib != null && obsInTargetLib.getCoverage() > 0){
			state = getState(obsInTargetLib, false);
			if (libName.toLowerCase().contains("transcr")){
				varStatInTransCancer = state;
				bestCancerTransCoverage = obsInTargetLib.getGoodReads();
			} else if (!libName.toLowerCase().contains("transcr")){
				varStatInGenomeCancer = state;
				bestCancerGenomeCoverage = obsInTargetLib.getGoodReads();
			}				
		}

		boolean seenInCancer = (state == SEEN || state == SEEN_STRONG);
		//System.out.println(libName);
		//System.out.println("\tcancerGenome:" + varStatInGenomeCancer + "\tCancerTranc:" + varStatInTransCancer);
		if (obsInMatchedLibs == null || obsInMatchedLibs.size() == 0){
			//System.out.println("\tno control");
			if (varStatInGenomeCancer == SEEN_STRONG || varStatInTransCancer == SEEN_STRONG ){
				variationType = VERIFICATION_TYPE.SEEN_STRONG;
				return VERIFICATION_TYPE.SEEN_STRONG;
			}
			if (varStatInGenomeCancer == SEEN || varStatInTransCancer == SEEN){
				variationType = VERIFICATION_TYPE.SEEN_WEAK;
				return VERIFICATION_TYPE.SEEN_WEAK;
			}
			if (varStatInGenomeCancer == NOT_SEEN || varStatInTransCancer == NOT_SEEN ){
				variationType = VERIFICATION_TYPE.NOT_SEEN;
				return VERIFICATION_TYPE.NOT_SEEN;
			}
			variationType = VERIFICATION_TYPE.NO_DATA;
			return VERIFICATION_TYPE.NO_DATA;
		}

		int i = -1;
		for (VariationObsRecord vobs:obsInMatchedLibs){
			i ++;
			if (vobs != null){
				state = getState(vobs, seenInCancer);
				//System.out.println("\tmatched_lib:"+matchedLibs.get(i));
				if (matchedLibs.get(i).toLowerCase().contains("control") || 
						matchedLibs.get(i).toLowerCase().contains("normal")){
					//System.out.println("control:" + vobs.toString() + "\t" + state);
					//matching lib is a control
					if (varStatInControl == UNDECIDED || vobs.getGoodReads() > bestControlCoverage){
						varStatInControl = state;
						bestControlCoverage = vobs.getGoodReads();
					}
				} else {
					//matching lib is a cancer
					//System.out.println("cancer:" + vobs.toString() + "\t" + state);
					if (matchedLibs.get(i).toLowerCase().contains("transcr")){
						if (varStatInTransCancer == UNDECIDED || vobs.getGoodReads() > bestCancerTransCoverage){
							varStatInTransCancer = state;
							bestCancerTransCoverage = vobs.getGoodReads();
						}
					} else {
						if (varStatInGenomeCancer == UNDECIDED || vobs.getGoodReads() > bestCancerGenomeCoverage){
							varStatInGenomeCancer = state;
							bestCancerGenomeCoverage = vobs.getGoodReads();
						}
					}
				}
			}
		}
		//System.out.println("\tinControl:" + varStatInControl);
		//System.out.println("matched:" + varStatInGenomeCancer + "\t" + varStatInTransCancer + "\t" + varStatInControl);
		int transCancerLibs = 0;
		int genomeCancerLibs = 0;

		if (VHDB_annotation != null){
			for (LibraryInfo li:VHDB_annotation.getCancerLibs()){
				if (li.getProtocol().toLowerCase().contains("transc")){
					transCancerLibs ++;
				} else if (li.getProtocol().toLowerCase().contains("genom") || li.getProtocol().toLowerCase().contains("exon")){
					genomeCancerLibs ++;
				}
			}
		}

		if (varStatInGenomeCancer == NOT_SEEN && varStatInTransCancer == SEEN_STRONG 
				|| genomeCancerLibs == 0 && transCancerLibs > 20){
			variationType = VERIFICATION_TYPE.RNA_EDIT;
			return VERIFICATION_TYPE.RNA_EDIT;
		}

		if (varStatInGenomeCancer == SEEN_STRONG || varStatInTransCancer == SEEN_STRONG){
			if (varStatInControl == NOT_SEEN){
				variationType = VERIFICATION_TYPE.SOMATIC;
				return VERIFICATION_TYPE.SOMATIC;
			} else 	if (varStatInControl == SEEN || varStatInControl == SEEN_STRONG){
				variationType = VERIFICATION_TYPE.GERMLINE;
				return VERIFICATION_TYPE.GERMLINE;
			} else {
				if (varStatInGenomeCancer == SEEN_STRONG || varStatInTransCancer == SEEN_STRONG){
					variationType = VERIFICATION_TYPE.SEEN_STRONG;
					return VERIFICATION_TYPE.SEEN_STRONG;
				} else {
					variationType = VERIFICATION_TYPE.SEEN_WEAK;
					return VERIFICATION_TYPE.SEEN_WEAK;
				}
			}
		}

		if ((varStatInGenomeCancer == SEEN) || varStatInTransCancer == SEEN ){
			if (varStatInControl == NOT_SEEN ){
				variationType = VERIFICATION_TYPE.SOMATIC_PUTATIVE;
				return VERIFICATION_TYPE.SOMATIC_PUTATIVE;
			} else 	if (varStatInControl == SEEN){
				variationType = VERIFICATION_TYPE.SEEN_WEAK; 
				return VERIFICATION_TYPE.GERMLINE_PUTATIVE; //NOTE it is supposed to be NORMAL_WEAK
			} else {
				variationType = VERIFICATION_TYPE.SEEN_WEAK;
				return VERIFICATION_TYPE.SEEN_WEAK;
			}
		}

		if (varStatInGenomeCancer == NOT_SEEN || varStatInTransCancer == NOT_SEEN ){
			variationType = VERIFICATION_TYPE.NOT_SEEN;
			return VERIFICATION_TYPE.NOT_SEEN;
		}

		variationType = VERIFICATION_TYPE.NO_DATA;
		return VERIFICATION_TYPE.NO_DATA;
		//this is most likely not an RNA_EDIT

	}

}
