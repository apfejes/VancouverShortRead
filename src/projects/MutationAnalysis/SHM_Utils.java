package src.projects.MutationAnalysis;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.Utils.GenomeItrIndexed;
import src.projects.MutationAnalysis.Utils.VariationUtils;
import src.projects.MutationAnalysis.objects.SNPSignatureRecord;
import src.projects.Utilities.Utils;

public class SHM_Utils {
	/**
	 * this function returns information such as frequency of mutated bases, the density of mutations, etc. 
	 * @param transcript
	 * @param chromosome 
	 * @param snps
	 * @param uniqueSNVsUsed
	 * @return
	 */
	public static SNPSignatureRecord getSNPSignatureRecord(Log_Buffer LB, int regionStart, int regionEnd, String chromosome, ArrayList<Tuple<SNP, HashSet<String>>> snps,
			boolean uniqueSNVsUsed, ArrayList <String> Motifs, GenomeItrIndexed genomeItr, int sampleNum, int obsMotifWindow) {

		int numSnps = 0;
		int uniqueSnps = 0; 
		int transitions = 0;
		int transversions = 0;
		int regionLength = 0;
		HashMap <String, Integer> mutationsInMotif = new HashMap <String, Integer> ();
		HashMap <String, Integer> basesInMotif = new HashMap <String, Integer> ();
		HashMap <Character, Integer> baseMutationCount = new HashMap <Character, Integer> ();
		HashMap <Character, Integer> baseCount = new HashMap <Character, Integer> ();
		HashMap <String, Integer> changeCount = new HashMap <String, Integer> ();
		for (char c1:"ACGT".toCharArray()){
			baseCount.put(c1, 0);
			baseMutationCount.put(c1, 0);
			for (char c2:"ACGT".toCharArray()){
				changeCount.put(c1+">"+c2, 0);
			}
		}

		HashSet <Integer> snpPositions = new HashSet <Integer> ();

		int start = snps.get(0).get_first().get_position();
		int end = snps.get(0).get_first().get_position();

		for (String mf:Motifs){
			basesInMotif.put(mf, 0);
			mutationsInMotif.put(mf, 0);
		}
		
		String seq = genomeItr.substringFast(chromosome, regionStart, regionEnd);
		String seqExtended = genomeItr.substringFast(chromosome, regionStart - obsMotifWindow, regionEnd + obsMotifWindow);
		ArrayList <HashMap <Character, Integer>> obsMotif = new ArrayList <HashMap <Character, Integer>> ();
		ArrayList <Integer> totalBasesObs = new ArrayList <Integer> ();
		for (int j=0; j<=2*obsMotifWindow; j++){
			HashMap <Character, Integer> h = new HashMap <Character, Integer> ();
			for (char base:"ACGT".toCharArray()){
				h.put(base, 0);
			}
			obsMotif.add(h);
			totalBasesObs.add(0);
		}
		
		HashSet <String> mutatedLibs = new HashSet <String> ();
		
		for (Tuple<SNP, HashSet<String>> t:snps){
			for (int j=0, i=t.get_first().get_position() - regionStart; i<=t.get_first().get_position() - regionStart + 2*obsMotifWindow; i++, j++){
				//if (j<0 || j>=seq.length()){
				//	continue;
				//}
				obsMotif.get(j).put(seqExtended.charAt(i), obsMotif.get(j).get(seqExtended.charAt(i)) + 1);
				totalBasesObs.set(j, totalBasesObs.get(j) + 1);
			}
			mutatedLibs.addAll(t.get_second());
			start = Utils.min2(start, t.get_first().get_position());
			end = Utils.max2(end, t.get_first().get_position());
			numSnps += t.get_second().size();
			uniqueSnps ++;

			int count = 1;
			if (!uniqueSNVsUsed){
				count = t.get_second().size();
			} 

			for (String mf:Motifs){
				if (isInMotif(t.get_first().get_chromosome(), t.get_first().get_position(), /*transcript.getStrand(),*/ mf, genomeItr)){
					//LB.debug("in motif snp: " + t.get_first().get_chromosome() +":"+t.get_first().get_position());
					mutationsInMotif.put(mf, mutationsInMotif.get(mf)+count);
				}
			}
			char ref = t.get_first().get_snp_cannonical();
			char obs = t.get_first().get_new_base();
			//if the coding strand is the forward strand
			String k=ref+">"+obs;
			changeCount.put(k, changeCount.get(k)+count);
			if (!snpPositions.contains(t.get_first().get_position())){
				baseMutationCount.put(ref, baseMutationCount.get(ref)+1);
			}
			
			snpPositions.add(t.get_first().get_position());
			if (ref == 'A'){
				if (obs == 'G'){
					transitions += count;
				} else {
					transversions += count;
				}
			} else if (ref == 'G'){
				if (obs == 'A'){
					transitions += count;
				} else {
					transversions += count;
				}
			} else if (ref == 'C'){
				if (obs == 'T'){
					transitions += count;
				} else {
					transversions += count;
				}
			} else if (ref == 'T'){
				if (obs == 'C'){
					transitions += count;
				} else {
					transversions += count;
				}
			}
		}


		for (int j=0; j<=2*obsMotifWindow; j++){
			for (char base:"ACGT".toCharArray()){
				obsMotif.get(j).put(base, (int)((obsMotif.get(j).get(base)/(double)totalBasesObs.get(j))*100));
			}
		}


		//LB.debug("seq : " + seq.substring(0, 50));
		//String seq = "ACGT";
		int i = regionStart;
		for (char c:seq.toCharArray()){
			if (!"ACGT".contains(c+"")){
				continue;
			}
			for (String mf:Motifs){
				//String tag="no";
				if (isInMotif(chromosome, i++, /*transcript.getStrand(),*/ mf, genomeItr)){
					basesInMotif.put(mf, basesInMotif.get(mf)+1);
					//tag = "yes";
				}
				//LB.debug("in motif base: " + chromosome+":"+ (i - 1) + "\t" + tag);					
			}
			regionLength++;
			baseCount.put(c, baseCount.get(c)+1);
		}

		//LB.debug(mutationsInMotif.get("WRCY") +"\t" + basesInMotif.get("WRCY"));
		/*
		for (String mf:Motifs){
			if (mutationsInMotif.get(mf) > basesInMotif.get(mf)){
				LB.error("error " + mf);
				LB.die();
			}
		}*/
		return new SNPSignatureRecord(numSnps, uniqueSnps, mutatedLibs.size(), sampleNum, transitions, transversions, 
				regionEnd - regionStart, mutationsInMotif, basesInMotif, baseMutationCount, baseCount, changeCount, obsMotif, uniqueSNVsUsed);
	}

	private static boolean isInMotif(String chromosome, int snpLoc, /*boolean strand,*/ String motifStr, GenomeItrIndexed genomeItr) {
		//check to see if the snpLoc is in motif WRCH (where D denotes adenosine (A), guanosine (G) or thymidine (T); Y denotes cytidine (C) or T; and W denotes A or	T)
		
		String motif = motifStr.split(":")[0];
		int motifBase = Integer.valueOf(motifStr.split(":")[1]);
		if (motifBase > 0){
			// ESCA-JAVA0264:
			String seq = genomeItr.substringFast(chromosome,snpLoc - motifBase + 1, snpLoc - motifBase + motif.length());
			if (isAMotif(seq, motif, true)){
				return true;
			}
			
			motifBase = motif.length() - motifBase;
			seq = genomeItr.substringFast(chromosome,snpLoc - motifBase + 1, snpLoc - motifBase + motif.length());
			if (isAMotif(seq, motif, false)){
				return true;
			}
			
		} else {
			for (int p=snpLoc - motif.length() + 1; p<=snpLoc + motif.length() - 1; p++){
				// ESCA-JAVA0264:
				//is there a motif at p
				String seq = genomeItr.substringFast(chromosome,p, p+motif.length()-1);

				if (isAMotif(seq, motif, true) || isAMotif(seq, motif, false)){
					return true;
				}
			}

		}
		
		return false;
	}

	/**
	 * if the seq of motif are a subsequence of each other return true
	 * @param seq
	 * @param motif
	 * @param strand
	 * @return
	 */
	private static boolean isAMotif(String seq, String motif, Boolean strand) {
		int i=0;
		for (char c:seq.toCharArray()){
			if (i >= motif.length()){
				break;
			}
			if (strand){
				if (!motifBases(motif.charAt(i), strand).contains(String.valueOf(c))){
					return false;
				}
			} else {
				if (!motifBases(motif.charAt(motif.length() - i - 1), strand).contains(String.valueOf(c))){
					return false;
				}				
			}
			i++;
		}
		return true;
	}

	private static String motifBases(char c, boolean strand){
		//D denotes adenosine (A), guanosine (G) or thymidine (T); Y denotes cytidine (C) or T; and W denotes A or	T
		String ret = "";
		switch (c){
		case 'A':
		case 'C':
		case 'G':
		case 'T': ret = String.valueOf(c); break; 

		case 'D': ret = "AGT";break;
		case 'Y': ret = "CT";break;
		case 'W': ret = "AT";break;
		case 'H': ret = "ACT";break;
		case 'R': ret = "AG";break;
		default: return null;
		}

		if (strand){
			return ret;
		} else {
			return VariationUtils.reveverseComplement(ret);
		}
	}

}
