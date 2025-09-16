package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.Utils.VariationUtils;


/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class SNPSignatureRecord {
	/* 
	 * total_snps\tdensity\ttransition_transversion_ratio\t%in_motif_snps\tA_T_ratio\tC_G_ratio\tC:G_A:T_ratio\t%A\t%C\t%G\t%T
	 * \t%A>C\t%A>G
	 * \t%A>T\t%C>A\t%C>G\t%C>T\t%G>A\t%G>C\t%G>T\t%T>A\t%T>C\t%T>G\tmutated_A\tmutated_C\tmutated_G\tmutated_T\tA\tC\tG\tT\
	 * ttransitions\ttransversions
	 * \tmutated_in_motif\tbases_in_motif\tmutated_libs\tmutations_per_lib
	 */
	
	private int numSnps;
	private int uniqueSnps; //number of unique snps (same snps in two libraries are counted once)
	private int mutatedLibs;
	private int allLibs;
	private int transitions;
	private int transversions;
	private int regionLength;
	private HashMap <String, Integer> mutationsInMotif;
	private HashMap <String, Integer> basesInMotif;
	private HashMap <Character, Integer> baseMutationCount; //number of mutations at each base
	private HashMap <Character, Integer> baseCount;
	private HashMap <String, Integer> changeCount; //number of changes for each mutation (for instance how many A>G's)
	private  ArrayList <HashMap <Character, Integer>> observedMotifs;
	
	private boolean uniqueSNVsUsed;
	private static final double GENOME_LENGTH = 3e9;
	private static final int NUM_SUMATIC_SNVS = 20000; //average number of somatic mutations in a cancer genome.
	private static final double TRANSITION_FREQ = 0.5;

	
	public SNPSignatureRecord (	
			int numSnps,
			int uniqueSnps,
			int mutatedLibs,
			int allLibs,
			int transitions,
			int transversions,
			int regionLength,
			HashMap <String, Integer> mutationsInMotif,
			HashMap <String, Integer> basesInMotif,
			HashMap <Character, Integer> baseMutationCount,
			HashMap <Character, Integer> baseCount,
			HashMap <String, Integer> changeCount, 
			ArrayList <HashMap <Character, Integer>> observedMotif,
			boolean uniqueSNVsUsed){
		
		this.numSnps = numSnps;
		this.uniqueSnps = uniqueSnps; 
		this.mutatedLibs = mutatedLibs;
		this.allLibs = allLibs;
		this.transitions = transitions;
		this.transversions = transversions;
		this.regionLength = regionLength;
		this.mutationsInMotif = mutationsInMotif;
		this.basesInMotif = basesInMotif;
		this.baseMutationCount = baseMutationCount;
		this.baseCount = baseCount;
		this.changeCount = changeCount;
		this.uniqueSNVsUsed = uniqueSNVsUsed;
		this.observedMotifs = observedMotif;
	}

	public int getNumSnps(){
		return numSnps;
	}
	public int getUniqueSnps(){
		return uniqueSnps;
	}

	public double getMutatedLibsDensity(){
		return ((double) numSnps) / regionLength / mutatedLibs;
	}

	public double getAllLibsDensity(){
		return ((double) numSnps) / regionLength / allLibs;

	}

	public int getTransitions(){
		return transitions;
	}
	public int getTransversions(){
		return transversions;
	}
	public int getRegionLength(){
		return regionLength;
	}
	public HashMap <String, Integer> getMutationsInMotif(){
		return mutationsInMotif;
	}
	
	public HashMap <String, Integer> getBasesInMotif(){
		return basesInMotif;
	}
	
	public HashMap <Character, Integer> getBaseMutationCount(){
		return baseMutationCount;
	}
	public HashMap <Character, Integer> getBaseCount(){
		return baseCount;
	}

	public HashMap <String, Integer> getChangeCount(){
		return changeCount;
	}

	public ArrayList <HashMap <Character, Integer>> getObservedMotif(){
		return observedMotifs;
	}
	
	public String header(){
		String mfs="";
		String bmfs="";
		for (String mf:basesInMotif.keySet()){
			if (mfs.length() == 0){
				mfs = "mutation_rate_in_motif_" + mf + "\tmutation_rate_outside_motif_"+mf+"\tp_value";
				bmfs = "bases_in_motif_" + mf + "\tmutated_in_motif_" + mf;
			} else {
				mfs += "\tmutation_rate_in_motif_" + mf + "\tmutation_rate_outside_motif_"+mf+"\tp_value";
				bmfs += "\tbases_in_motif_" + mf + "\tmutated_in_motif_" + mf;
			}
		}
		return "log_p_value\ttotal_snps\tunique_snps\tmutated_libs\tdensity_mutated_libs\tdensity_all_libs\t" +
				"transition_transversion_ratio\ttransition_transversion_Pvalue\t" +
				mfs+"\tA_T_ratio\tA_T_Pvalue\tC_G_ratio\tC_G_Pvalue\tC:G_A:T_ratio\tC:G_A:T_Pvalue\tSHM_INDICATOR\t" +
				"%A\t%C\t%G\t%T\t" +
				"%A>C\t%A>G\t%A>T\t%C>A\t%C>G\t%C>T\t%G>A\t%G>C\t%G>T\t%T>A\t%T>C\t%T>G\t" +
				"mutated_A\tmutated_C\tmutated_G\tmutated_T\t" +
				"A\tC\tG\tT\t" +
				"transitions\ttransversions\t" +
				bmfs;		
	}
	
	public double getLogPValue(){

		double p = ((double) regionLength) / GENOME_LENGTH;

		double pvalue = VariationUtils.ErfBasedProb(p, NUM_SUMATIC_SNVS*allLibs, numSnps);

		if (pvalue <= 0){
			pvalue = -Double.MAX_EXPONENT;
		} else {
			pvalue = Math.log10(pvalue);
		}

		return pvalue;
	}
	
	public double getTriTrvRatio(){
		double tr = ((double) transitions )/ 1.0;
		if (transversions != 0){
			tr = ((double) transitions )/ transversions;
		}
		return tr;		
	}

	public double getTriTrvPvalue(){
		if (transitions < TRANSITION_FREQ * (transitions + transversions)){
			return 0.5;
		}
		return VariationUtils.ErfBasedProb(TRANSITION_FREQ, transitions + transversions, transitions);		
	}

	public ArrayList <Tuple <String, Double>> getMotifPvalue(){
		
		ArrayList <Tuple <String, Double>> res = new ArrayList <Tuple <String, Double>> ();  
		
		double motifPvalue = 0.0;

		for (String mf:basesInMotif.keySet()){
			if (basesInMotif.get(mf) == 0){
				basesInMotif.put(mf, 1);
			}
			
			//double d = ((double) mutationsInMotif.get(mf)/numSnps)*((double) regionLength/basesInMotif.get(mf));
			int sumBaseCount = 0;
			for (int v:baseCount.values()){
				sumBaseCount += v;
			}
			double p = ((double) basesInMotif.get(mf))/ sumBaseCount;
					
			if (uniqueSNVsUsed){
				// ESCA-JAVA0076:
				//motifPvalue  = VariationUtils.ErfBasedProb(p, uniqueSnps, mutationsInMotif.get(mf));
				if (mutationsInMotif.get(mf)/(double)uniqueSnps < p){
					motifPvalue = 0.5;
				} else {
					motifPvalue  = Math.pow(10, VariationUtils.ErfBasedProb(p, uniqueSnps, mutationsInMotif.get(mf)));
				}
			} else {
				// ESCA-JAVA0076:
				//motifPvalue  = VariationUtils.ErfBasedProb(p, numSnps, mutationsInMotif.get(mf));
				if (mutationsInMotif.get(mf)/(double)numSnps < p){
					motifPvalue = 0.5;
				} else {
					motifPvalue  = VariationUtils.ErfBasedProb(p, numSnps, mutationsInMotif.get(mf));
				}
			}
			res.add(new Tuple <String, Double> (mf, motifPvalue));			
		}
		
		return res;
	}

	public ArrayList <Tuple <String, Double>> getMotifPvaluePrint(){
		
		ArrayList <Tuple <String, Double>> res = new ArrayList <Tuple <String, Double>> ();  
		
		double motifPvalue = 0.0;

		for (String mf:basesInMotif.keySet()){
			if (basesInMotif.get(mf) == 0){
				basesInMotif.put(mf, 1);
			}
			
			System.out.println("basesInMotif.get(mf):" + basesInMotif.get(mf));
			
			//double d = ((double) mutationsInMotif.get(mf)/numSnps)*((double) regionLength/basesInMotif.get(mf));
			int sumBaseCount = 0;
			for (int v:baseCount.values()){
				sumBaseCount += v;
			}
			double p = ((double) basesInMotif.get(mf))/ sumBaseCount;
			System.out.println("sumBases:" + sumBaseCount);
			System.out.println("mutations in motif:"+mutationsInMotif.get(mf));
			System.out.println("mutations in motif ratio:"+mutationsInMotif.get(mf)/(double)numSnps);
			System.out.println("p:" + p);
			if (uniqueSNVsUsed){
				// ESCA-JAVA0076:
				//motifPvalue  = VariationUtils.ErfBasedProb(p, uniqueSnps, mutationsInMotif.get(mf));
				motifPvalue  = Math.pow(10, VariationUtils.logBinomialBasedProb(p, uniqueSnps, mutationsInMotif.get(mf)));
			} else {
				// ESCA-JAVA0076:
				//motifPvalue  = VariationUtils.ErfBasedProb(p, numSnps, mutationsInMotif.get(mf));
				motifPvalue  = Math.pow(10, VariationUtils.logBinomialBasedProb(p, numSnps, mutationsInMotif.get(mf)));
			}
			System.out.println("pv:" + motifPvalue);
			System.out.println("epv:" + VariationUtils.ErfBasedProb(p, numSnps, mutationsInMotif.get(mf)));
			System.out.println("uniq:" + uniqueSnps);
			System.out.println("snps:" + numSnps);
			res.add(new Tuple <String, Double> (mf, motifPvalue));			
		}
		
		return res;
	}

	
	public double getGCtoATpvalue(){
		double GCtoATpvalue = 1.0;
		if (baseCount.get('A') + baseCount.get('T') + baseCount.get('C') + baseCount.get('G') != 0){
			double p = (baseCount.get('C') + baseCount.get('G')) /((double) baseCount.get('A') + baseCount.get('T') 
					+ baseCount.get('C') + baseCount.get('G'));
			int n = baseMutationCount.get('A') + baseMutationCount.get('T') + baseMutationCount.get('G')
					+ baseMutationCount.get('C');
			int x = baseMutationCount.get('G') + baseMutationCount.get('C');
			if (n != 0){
				//GCtoATpvalue = VariationUtils.ErfBasedProb(p, n, x);
				if ((double)x/n < p){
					GCtoATpvalue = 0.5;
				} else {
					GCtoATpvalue = Math.pow(10, VariationUtils.logBinomialBasedProb(p, n, x));
				}
			}
		}
		return GCtoATpvalue;
	}
	
	public double getMutationDensity(char ref, char obs){
		int sumBaseCount = 0;
		for (int v:baseCount.values()){
			sumBaseCount += v;
		}

		double expected;
		if (uniqueSNVsUsed){
			expected = uniqueSnps * (baseCount.get(ref)/(double) sumBaseCount)/4.0;
		} else {
			expected = numSnps * (baseCount.get(ref)/(double) sumBaseCount)/4.0;
		}
		
		return  changeCount.get(ref +">"+obs) / expected;
	}
	
	public String getSummary(){
		double mtp = -1;
		String mp="";
		for (Tuple <String, Double> t:getMotifPvalue()){
			
			if (mp.length() == 0){
				mtp = t.get_second();
				mp = ""+t.get_second();
			} else {
				mp = ","+t.get_second();
			}
		}
		double ttp = getTriTrvPvalue();
		double gcat = getGCtoATpvalue();
		return "transition/transvertion pvalue:"+ttp+ "\tin_motif_pvalue:"+mp+"\tGCtoAT_pvalue:"+gcat+"\tSHM_indicator:"+Math.pow(ttp * mtp* gcat, 1.0/3.0);
	}
	
	public double getMotifMutationEnrichment(String mf){
		if (basesInMotif.get(mf) == 0){
			return 0.0;
		}
		
		double expectedSNPsInMotif= 0;
		int sumBaseCount = 0;
		for (int v:baseCount.values()){
			sumBaseCount += v;
		}
		
		if (uniqueSNVsUsed){
			expectedSNPsInMotif = uniqueSnps * (basesInMotif.get(mf)/(double) (sumBaseCount));
		} else {
			expectedSNPsInMotif = numSnps * (basesInMotif.get(mf)/(double) (sumBaseCount));
		}
		
		return mutationsInMotif.get(mf)/ expectedSNPsInMotif;
	}
	public double getCGmutationEnrichment(){
		double expected;
		if (uniqueSNVsUsed){
			expected = uniqueSnps * ((double)(baseCount.get('C') + baseCount.get('G'))/(baseCount.get('C') + baseCount.get('G') + baseCount.get('A') + baseCount.get('T'))); 
		} else {
			expected = numSnps * ((double)(baseCount.get('C') + baseCount.get('G'))/(baseCount.get('C') + baseCount.get('G') + baseCount.get('A') + baseCount.get('T')));
		}
		return (baseMutationCount.get('C') + baseMutationCount.get('G'))/expected;
	}
	
	public double getCGmutationRate(){
		return (baseMutationCount.get('C') + baseMutationCount.get('G'))/(baseCount.get('G') + baseCount.get('C') + 0.00001);
	}

	public double getATmutationRate(){
		return (baseMutationCount.get('A') + baseMutationCount.get('T'))/(baseCount.get('A') + baseCount.get('T') + 0.00001);
	}

	public String toString(){
		
		
		double tr = transitions / 1.0;
		if (transversions != 0){
			tr = ((double) transitions )/ transversions;
		}
		double trPvalue = VariationUtils.ErfBasedProb(TRANSITION_FREQ, transitions + transversions, transitions);
		String ret = getLogPValue() +"\t"+ numSnps + "\t" + uniqueSnps + "\t" + mutatedLibs + "\t" + 
			getMutatedLibsDensity() + "\t" + getAllLibsDensity() + "\t" + tr + "\t" + trPvalue;

		double motifPvalue = 0.0;

		for (String mf:basesInMotif.keySet()){
			if (basesInMotif.get(mf) == 0){
				basesInMotif.put(mf, 1);
			}
			
			//double d = ((double) mutationsInMotif.get(mf)/numSnps)*((double) regionLength/basesInMotif.get(mf));
			int sumBaseCount = 0;
			for (int v:baseCount.values()){
				sumBaseCount += v;
			}
			
			
			double mutationRateInMotif = mutationsInMotif.get(mf)/(double) basesInMotif.get(mf);
			double mutationRateOutsideMotif = 0;
			if (uniqueSNVsUsed){
				mutationRateOutsideMotif = (uniqueSnps - mutationsInMotif.get(mf))/(double) (sumBaseCount - basesInMotif.get(mf));
			} else {
				mutationRateOutsideMotif = (numSnps - mutationsInMotif.get(mf))/(double) (sumBaseCount - basesInMotif.get(mf));
			}
			double p = ((double) basesInMotif.get(mf))/ sumBaseCount;
					
			if (uniqueSNVsUsed){
				// ESCA-JAVA0076:
				//motifPvalue  = VariationUtils.ErfBasedProb(p, uniqueSnps, mutationsInMotif.get(mf));
				motifPvalue  = Math.pow(10, VariationUtils.logBinomialBasedProb(p, uniqueSnps, mutationsInMotif.get(mf)));
			} else {
				// ESCA-JAVA0076:
				//motifPvalue  = VariationUtils.ErfBasedProb(p, numSnps, mutationsInMotif.get(mf));
				motifPvalue  = Math.pow(10, VariationUtils.logBinomialBasedProb(p, numSnps, mutationsInMotif.get(mf)));
			}
			ret +="\t" + mutationRateInMotif + "\t" + mutationRateOutsideMotif + "\t" + motifPvalue;
		}
		
		double AtoTpvalue = 1.0;
		if (baseCount.get('T') + baseCount.get('A') != 0){
			double p = baseCount.get('A')/((double) baseCount.get('T') + baseCount.get('A'));
			int n = baseMutationCount.get('A') + baseMutationCount.get('T');
			int x = baseMutationCount.get('A') ;
			if (n != 0){
				// ESCA-JAVA0076:
				//AtoTpvalue = VariationUtils.ErfBasedProb(p, n, x);
				AtoTpvalue = Math.pow(10, VariationUtils.logBinomialBasedProb(p, n, x));
			} 
			//System.out.println("p:"+p+" n:"+ n + " x:"+ x + " pvalue:"+AtoTpvalue);
		}
		
		if (baseMutationCount.get('T') == 0 && baseMutationCount.get('A') == 0){
			ret += "\t-0.1" + "\t" + AtoTpvalue ;
		} else if (baseMutationCount.get('T') == 0){
			ret += "\t" + (baseMutationCount.get('A')/(double) baseCount.get('A'))/(1.0/(double) baseCount.get('T')) 
			+ "\t" + AtoTpvalue ;
		} else {
			ret += "\t" + 
			(baseMutationCount.get('A')/(double) baseCount.get('A'))/(baseMutationCount.get('T')/(double) baseCount.get('T')) 
			+ "\t" + AtoTpvalue ;
		}

		double GtoCpvalue = 1.0;
		if (baseCount.get('G') + baseCount.get('C') != 0){
			double p = baseCount.get('C')/((double) baseCount.get('G') + baseCount.get('C'));
			int n = baseMutationCount.get('C') + baseMutationCount.get('G');
			int x = baseMutationCount.get('C') ;
			if (n != 0){
				//GtoCpvalue = VariationUtils.ErfBasedProb(p, n, x);
				GtoCpvalue = Math.pow(10, VariationUtils.logBinomialBasedProb(p, n, x));
			}
		}

		if (baseMutationCount.get('G') ==0 && baseMutationCount.get('C') ==0 ){
			ret += "\t-0.1\t" + GtoCpvalue ;	
		} else if (baseMutationCount.get('G') ==0){
			ret += "\t" + (baseMutationCount.get('C')/(double) baseCount.get('C'))/(1.0/(double) baseCount.get('G')) 
			+ "\t" + GtoCpvalue ;
		} else {
			ret += "\t" + 
			(baseMutationCount.get('C')/(double) baseCount.get('C'))/(baseMutationCount.get('G')/(double) baseCount.get('G')) 
			+ "\t" + GtoCpvalue ;
		}

		double GCtoATpvalue = 1.0;
		if (baseCount.get('A') + baseCount.get('T') + baseCount.get('C') + baseCount.get('G') != 0){
			double p = (baseCount.get('C') + baseCount.get('G')) /((double) baseCount.get('A') + baseCount.get('T') 
					+ baseCount.get('C') + baseCount.get('G'));
			int n = baseMutationCount.get('A') + baseMutationCount.get('T') + baseMutationCount.get('G')
					+ baseMutationCount.get('C');
			int x = baseMutationCount.get('G') + baseMutationCount.get('C');
			if (n != 0){
				//GCtoATpvalue = VariationUtils.ErfBasedProb(p, n, x);
				GCtoATpvalue = Math.pow(10, VariationUtils.logBinomialBasedProb(p, n, x));
			}
		}

		if (baseMutationCount.get('A') + baseMutationCount.get('T') != 0){
			ret += "\t" + ((baseMutationCount.get('C')+baseMutationCount.get('G'))/(double) (baseCount.get('C')+baseCount.get('G'))/
						(((baseMutationCount.get('A')+
								baseMutationCount.get('T'))/(double) (baseCount.get('A')+baseCount.get('T'))))) 
								+ "\t" + GCtoATpvalue;
		} else {
			ret += "\t" + ((baseMutationCount.get('C')+baseMutationCount.get('G'))/(double) (baseCount.get('C')+baseCount.get('G'))/
					(1.0/(double) (baseCount.get('A')+baseCount.get('T')))) + "\t" + GCtoATpvalue;
		}
		// ESCA-JAVA0076:
		if (motifPvalue < 1e-10){
			motifPvalue = 1e-10;
		}
		// ESCA-JAVA0076:
		if (GCtoATpvalue < 1e-10){
			GCtoATpvalue = 1e-10;
		}
		// ESCA-JAVA0076:
		if (trPvalue < 1e-10){
			trPvalue = 1e-10;
		}

		double SHM_indicator = Math.pow(motifPvalue * GCtoATpvalue * trPvalue, 1.0/3.0);
		ret += "\t" + SHM_indicator;
		
		double sum = 0.0;
		for (char c:"ACGT".toCharArray()){
			if (baseCount.get(c)==0){
				baseCount.put(c, 1);
			}
			sum += (baseMutationCount.get(c)/(double) baseCount.get(c));
		}

		for (char c:"ACGT".toCharArray()){
			// ESCA-JAVA0076:
			ret += "\t" + (baseMutationCount.get(c)/(double) baseCount.get(c))/sum*100.0;
		}

		sum = 0.0;
		for (char c1:"ACGT".toCharArray()){
			for (char c2:"ACGT".toCharArray()){
				if (c1 == c2){
					continue;
				}
				sum += changeCount.get(c1+">"+c2)/(double) baseCount.get(c1);
			}
		}
		for (char c1:"ACGT".toCharArray()){
			for (char c2:"ACGT".toCharArray()){
				if (c1 == c2){
					continue;
				}
				// ESCA-JAVA0076:
				ret += "\t" + (changeCount.get(c1+">"+c2)/(double) baseCount.get(c1))/sum*100.0;
			}
		}
		
		for (char c:"ACGT".toCharArray()){
			ret += "\t" + baseMutationCount.get(c);
		}

		for (char c:"ACGT".toCharArray()){
			ret += "\t" + baseCount.get(c);
		}
		
		ret += "\t" + transitions + "\t" + transversions;
		
		for (String mf:basesInMotif.keySet()){
			ret +="\t" + basesInMotif.get(mf) + "\t" + mutationsInMotif.get(mf);
		}
		
		return ret;
		
	}
}
