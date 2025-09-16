package src.projects.MutationAnalysis;
import java.io.File;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.Random;


import net.sf.samtools.CigarElement;
import net.sf.samtools.CigarOperator;
import net.sf.samtools.SAMFileReader;
import net.sf.samtools.SAMRecord;
import net.sf.samtools.util.CloseableIterator;


import src.lib.CurrentVersion;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.Utils.GenomeItrIndexed;
import src.projects.MutationAnalysis.objects.AlignmentRecord;
import src.projects.MutationAnalysis.objects.VariationObservationRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.VariationRecord;

// ESCA-JAVA0258:
/**
 * 
 * @author alirezak
 * @version 1.0
 * This class uses an index on a samtools pileup file to efficiently browse the pileup
 *
 */

public class BAMBrowser{
	
	/**
	 * 
	 * @author alirezak
	 *
	 */
	public static class BaseInfo {
		BaseInfo(char base, int baseQual, int mappingQual){
			this.base = base;
			this.baseQual = baseQual;
			this.mappingQual = mappingQual;
		}
		
		private char base;
		private int baseQual;
		private int mappingQual;
		
		public char getBase() { return base;}
		public int getBaseQual () {return baseQual;}
		public int getMappingQual () {return mappingQual;}
		
	}
	
	private SAMFileReader samReader;
	public static final String  INDEX_EXTENTION = ".bai";
	
	private static Log_Buffer LB;

	private static GenomeItrIndexed genomeItr = null;
	static final Comparator<Tuple <Integer, Integer>> ORDER_TUPLE_FIRST=
		new Comparator<Tuple <Integer, Integer>>() {
		public int compare(Tuple <Integer, Integer>e1, Tuple <Integer, Integer>e2) {
			return e1.get_first() - e2.get_first();
		}
	};
	public static final char INS_MARKER = '*';
	public static final char DEL_MARKER = '-';
	public static final char N_MARKER = '.';

	public static final char EMPTY_MARKER = ' ';
	private static final int MAX_READ_LENGTH = 200;
	private static final int MAX_COVERAGE = 10000;
	private static final int MAX_VARIATION_LENGTH = 100;

	public void close(){ 
		samReader.close();
	}
	/*
	private BAMBrowser(Log_Buffer lob, String bamFileName, String genomePath) throws Exception {
		LB = lob;
		// ESCA-JAVA0169:
		try{
			samReader = new SAMFileReader(new File(bamFileName), new File(bamFileName + INDEX_EXTENTION), true);
		} catch (Exception e) {
			throw e;
		}
		if (genomeItr == null){
			genomeItr = new GenomeItrIndexed(LB, genomePath);
		}
	}
   */
	
	private BAMBrowser(Log_Buffer lob, String bamFileName, String bamIndex, String genomePath, String constantFile) throws Exception {
		LB = lob;
		// ESCA-JAVA0169:
		try{
			samReader = new SAMFileReader(new File(bamFileName), new File(bamIndex), true);
		} catch (Exception e) {
			throw e;
		}
		if (genomeItr == null && genomePath != null && constantFile != null){
			genomeItr = new GenomeItrIndexed(LB, genomePath, constantFile);
		}
	}

	/*
	public static BAMBrowser getInstance(Log_Buffer lob, String bamFileName, String genomePath) {
		if (bamFileName == null){
			return null;
		}
		if (!Utils.fileExists(bamFileName)) {
			LB.error("bam file does not exists " + bamFileName);
			return null;
		}

		if (!Utils.fileExists(bamFileName + INDEX_EXTENTION)) {
			LB.error("bam index file does not exists " + bamFileName + INDEX_EXTENTION);
			return null;
		}

		try {
			return new BAMBrowser(lob, bamFileName, genomePath) ;
		} catch (Exception e) {
			return null;
		}
	}

	*/
	public static BAMBrowser getInstance(Log_Buffer LB, String bamFileName, String bamIndex, String genomePath, String constantFile) {
		//System.out.println("@@ bam file for " + bamFileName);
		if (bamFileName == null || bamIndex == null){
			return null;
		}

		if (!Utils.fileExists(bamFileName)) {
			LB.error("bam file does not exists " + bamFileName);
			return null;
		}
		if (!Utils.fileExists(bamIndex)) {
			LB.error("bam index file does not exists " + bamFileName);
			return null;
		}

		try {
			return new BAMBrowser(LB, bamFileName, bamIndex, genomePath, constantFile) ;
		} catch (Exception e) {
			LB.error("can not instantiat a BAMBrowser for " + bamFileName);
			return null;
		}
	}
	
	public CloseableIterator <SAMRecord> getIterator(){
		CloseableIterator <SAMRecord>  it = null;
		// ESCA-JAVA0166:
		try{
			it = samReader.iterator();
		} catch (Exception e){ 
			return null;
		}
		
		return it;

	}

	/**
	 * return reference and a list of reads along with their mapping qualities. 
	 * include only the reads that are within targetStart and targetEnd
	 * @param chr
	 * @param start
	 * @param end
	 * @param targetStart
	 * @param targetEnd
	 * @return Tuple <reference, ArrayList <Tuple <AlignmentSequence, MappingQuality>>
	 */

	public AlignmentRecord  getAlignments(String chr, int start, int end, int targetStart, int targetEnd) {

		if (genomeItr.getChromosomeLength(chr) <= end){
			LB.error("query out of chromosome range " + genomeItr.getChromosomeLength(chr));
			return null;
		}
		CloseableIterator <SAMRecord>  it = null;
		try{
			it = samReader.query(chr, start, end, false);
		} catch (Exception e){
			return null;
		}
		ArrayList <SAMRecord> records = new ArrayList <SAMRecord> ();
		// ESCA-JAVA0254:
		int refStart = start;
		int refEnd = end;
		while (it.hasNext()){
			SAMRecord sr = null;
			try{
				sr = it.next();
			} catch (Exception e){ 
				continue;
			}
			if (sr.getCigar().getCigarElements().size() == 0 || sr.getAlignmentEnd() == 0){
				continue;
			}
			if (sr.getAlignmentStart() > targetEnd || sr.getAlignmentEnd() < targetStart){
				//this read does not overlap the target region
				continue;
			}
			if (sr.getAlignmentEnd() - sr.getAlignmentStart() + 1 > MAX_READ_LENGTH){
				continue;
			}
			if (records.size() >= MAX_COVERAGE){
				break;
			}
			records.add(sr);
			refStart = Utils.min2(refStart, sr.getAlignmentStart());
			refEnd = Utils.max2(refEnd, sr.getAlignmentEnd());
		}
		it.close();
		if (records.size() == 0 || records.size() >= MAX_COVERAGE){
			return nullAlignmentRecord(chr, start, end);
		}
		//finding insertions.
		ArrayList <Tuple <Integer, Integer>> insertions = new ArrayList <Tuple <Integer, Integer>> ();
		for (SAMRecord sr : records){
			int index = 0;
			for (CigarElement ce : sr.getCigar().getCigarElements()){
				int len = ce.getLength();
				if (ce.getOperator() == CigarOperator.I){
					insertions.add(new Tuple <Integer, Integer> (index + sr.getAlignmentStart() - refStart, len));
					//LB.debug("insertion " + (index + sr.getAlignmentStart() - refStart) + ", " + len);
				} else if (ce.getOperator() != CigarOperator.S && ce.getOperator() != CigarOperator.H){
					index += len;					
				} 	
			}
		}
		
		//applying insertions to the reference
		Collections.sort(insertions, ORDER_TUPLE_FIRST);
		String reference = getReference(chr, refStart, refEnd);
		String tmpRef = "";
		int lastInsStart = 0;
		for (int i=0; i<insertions.size(); i++){
			int j = i + 1;
			int maxLen = insertions.get(i).get_second();
			for (;j<insertions.size(); j++){
				if (insertions.get(j).get_first() != insertions.get(i).get_first()){
					break;
				}
			}
			tmpRef += reference.substring(lastInsStart, insertions.get(i).get_first()) + 
						padString(maxLen, String.valueOf(INS_MARKER));
			lastInsStart = insertions.get(i).get_first();
			// ESCA-JAVA0119: change of the loop index OK.
			i = j - 1;
		}
		reference = tmpRef + reference.substring(lastInsStart, reference.length());
		//applying insertions to the alignments
		ArrayList <String> aligns = new ArrayList <String> ();
		ArrayList <Integer> mappingQuality = new ArrayList <Integer> ();
		ArrayList <Integer> baseQuality = new ArrayList <Integer> ();
		ArrayList <Boolean> hasIndels = new ArrayList <Boolean> ();
		
		for (SAMRecord sr : records){
			int padLength =  numNonInsertBases(reference, sr.getAlignmentStart() - refStart);
			int refIndex = padLength;
			int readIndex = 0;
			int qualIndex = 0;
			boolean hasIndelsFlag = false;
			byte [] baseQualByte = sr.getBaseQualities();
			ArrayList <Short> curBaseQual = new ArrayList <Short>();
			int snpSumBaseQual = 0;
			int snpBaseQualCount = 0;
			String curRead = sr.getReadString();
			String curAlign = padString(padLength, " ");
			for (int ii=0; ii<padLength; ii++){
				curBaseQual.add(Short.MIN_VALUE);
			}
			for (CigarElement ce : sr.getCigar().getCigarElements()){
				int len = ce.getLength();
				if (ce.getOperator() == CigarOperator.M){
					int k = 0;
					while (k < len && refIndex < reference.length()) {
						if (reference.charAt(refIndex) != INS_MARKER){
							curAlign += curRead.charAt(readIndex);
							Integer s = Integer.valueOf(baseQualByte[readIndex]);
							curBaseQual.add(s.shortValue());
							if (qualIndex + sr.getAlignmentStart() >= targetStart && 
								qualIndex + sr.getAlignmentStart() <= targetEnd){
								snpSumBaseQual +=  Integer.valueOf(baseQualByte[readIndex]);
								snpBaseQualCount++;
							}
							k ++;
							readIndex++;
							qualIndex ++;
						} else {
							curAlign += INS_MARKER;
						}
						refIndex ++;
					}
				} else if (ce.getOperator() == CigarOperator.I){
					hasIndelsFlag = true;
					int k = 0;
					while (k < len && readIndex < curRead.length()) {
						curAlign += curRead.charAt(readIndex);
						Integer s = Integer.valueOf(baseQualByte[readIndex]);
						curBaseQual.add(s.shortValue());
						if (qualIndex + sr.getAlignmentStart() >= targetStart && 
								qualIndex + sr.getAlignmentStart() <= targetEnd){
								snpSumBaseQual +=  Integer.valueOf(baseQualByte[readIndex]);
								snpBaseQualCount++;

						}

						k ++;
						refIndex ++;
						readIndex++;
					}
					while (refIndex < reference.length() && reference.charAt(refIndex) == INS_MARKER) {
						curAlign += INS_MARKER;
						curBaseQual.add(Short.MIN_VALUE);
						refIndex ++;
					}
					
				} else if (ce.getOperator() == CigarOperator.D || ce.getOperator() == CigarOperator.P){
					hasIndelsFlag = ce.getOperator() == CigarOperator.D;
					int k = 0;
					while (k < len && refIndex < reference.length()) {
						curAlign += DEL_MARKER;
						curBaseQual.add(Short.MIN_VALUE);
						if (reference.charAt(refIndex) != INS_MARKER) {
							k ++;
						}
						refIndex ++;
					}
					
				} else if (ce.getOperator() == CigarOperator.S){
					curRead = curRead.substring(len, curRead.length());
				} else if (ce.getOperator() == CigarOperator.H){
					
				} else if (ce.getOperator() == CigarOperator.N){
					int k = 0;
					while (k < len) {
						if (reference.charAt(refIndex) != INS_MARKER){
							curAlign += N_MARKER;
							curBaseQual.add(Short.MIN_VALUE);
							k ++;
						} else {
							curAlign += N_MARKER;
							curBaseQual.add(Short.MIN_VALUE);
						}
						refIndex ++;
					}

				}
				if (refIndex >= reference.length()){
					break;
				}
			}
			assert(curAlign.length() == curBaseQual.size());
			if (snpBaseQualCount != 0){
				baseQuality.add((int) (snpSumBaseQual / (float) snpBaseQualCount));
			} else {
				baseQuality.add(0);
			}
			aligns.add(curAlign);
			mappingQuality.add(sr.getMappingQuality());
			hasIndels.add(hasIndelsFlag);
		}
		return TrimAlignmentRecord(start, end, refStart, chr, reference, aligns, mappingQuality, baseQuality, hasIndels);
	}

	/**
	 * return the observation information for the input variation
	 * @param variation
	 * @param minBaseQuality
	 * @param minMappingQuality
	 * @return VariationObservationRecord  
	 */
	
	public VariationObservationRecord  getObservationRecord(VariationRecord variation, int minBaseQuality, int minMappingQuality) {
		
		String chr = variation.getChr();
		int start = variation.getStart();
		int end = variation.getEnd();
		
		if (end - start > MAX_VARIATION_LENGTH){
			return null;
		}

		if (genomeItr.getChromosomeLength(chr) <= end){
			LB.error("query out of chromosome range " + genomeItr.getChromosomeLength(chr));
			return null;
		}
		CloseableIterator <SAMRecord>  it = null;
		try{
			it = samReader.query(chr, start, end, false);
		} catch (Exception e){ 
			return null;
		}
		ArrayList <SAMRecord> records = new ArrayList <SAMRecord> ();
		// ESCA-JAVA0254:
		int refStart = start;//Integer.MAX_VALUE;
		int refEnd = end;//-1;
		while (it.hasNext()){
			SAMRecord sr = null;
			try{
				sr = it.next();
			} catch (Exception e){ 
				continue;
			}
			if (sr.getCigar().getCigarElements().size() == 0 || sr.getAlignmentEnd() == 0){
				continue;
			}
			if (sr.getAlignmentStart() > end || sr.getAlignmentEnd() < start){
				//this read does not overlap the target region
				continue;
			}
			if (sr.getAlignmentEnd() - sr.getAlignmentStart() + 1 > MAX_READ_LENGTH){
				continue;
			}
			//LB.debug("adding record " + sr.getAlignmentStart() + "," + sr.getAlignmentEnd()+"\n"+sr.getReadString());
			if (records.size() >= MAX_COVERAGE){
				break;
			}
			records.add(sr);
			refStart = Utils.min2(refStart, sr.getAlignmentStart());
			refEnd = Utils.max2(refEnd, sr.getAlignmentEnd());
		}
		it.close();
		if (records.size() == 0 ){
			return new VariationObservationRecord(variation, records.size(), 0, 0, 0, 0, 0);
		}
		if (records.size() >= MAX_COVERAGE){
			return new VariationObservationRecord(variation, records.size(), -1, -1, -1, -1, -1);
		}
		
		//handling indels.
		int varObs = 0;
		int goodVarObs = 0;
		int maxVarObsMappingQual = 0;
		int maxVarObsBaseQual = 0;
		int goodReads = 0;

		if (variation.getType() == VariationRecord.INDEL_CLASS_DELETION || 
				variation.getType() == VariationRecord.INDEL_CLASS_INSERTION){
			for (SAMRecord sr : records){
				int index = 0;
				boolean observed = false;
				int quality = -1;
				for (CigarElement ce : sr.getCigar().getCigarElements()){
					int len = ce.getLength();
					if (ce.getOperator() == CigarOperator.I || ce.getOperator() == CigarOperator.D){
						//if the current indel location coincide the input indel events this read supports the input variation.
						if (index + sr.getAlignmentStart() >= start && index + sr.getAlignmentStart() <= end){
							observed = true;
							quality = sr.getMappingQuality();
							break;
						}
						if (ce.getOperator() == CigarOperator.D){
							index += len;
						}
					} else if (ce.getOperator() != CigarOperator.S && ce.getOperator() != CigarOperator.H){
						index += len;					
					} 	
					if (index + sr.getAlignmentStart() > end){
						break;
					}
				}
				if (quality >= minMappingQuality){
					goodReads ++;
				}
				if (observed){
					varObs ++;
					if (quality >= minMappingQuality){
						goodVarObs ++;
					}
					maxVarObsMappingQual = Utils.max2(quality, maxVarObsMappingQual);
				}
			}
			return new VariationObservationRecord(variation, records.size(), varObs, goodReads, goodVarObs, 
					maxVarObsMappingQual, 0);
		}
		
		//handling snps
		for (SAMRecord sr : records){
			int readIndex = 0;
			int skipping = start - sr.getAlignmentStart();
			boolean observed = false;
			int mappingQuality = sr.getMappingQuality();
			int baseQuality = -1;
			String readSeq = sr.getReadString();
			//LB.debug(sr.getAlignmentStart() + "\t" + sr.getCigarString() + "\t" + sr.getReadString() + "\tskip: " + skipping );
			for (CigarElement ce : sr.getCigar().getCigarElements()){
				int len = ce.getLength();
				
				if (ce.getOperator() == CigarOperator.S){
					skipping += len;
					continue;
				}

				if (skipping < 0 || readIndex >= readSeq.length()){
					break;
				}

				if (ce.getOperator() == CigarOperator.I){
					readIndex += len;
					continue;
				}
				if (ce.getOperator() == CigarOperator.D || ce.getOperator() == CigarOperator.N){
					skipping -= len;
					continue;
				}
				if (ce.getOperator() == CigarOperator.M){
					if (skipping > len){
						skipping -= len;
						readIndex += len;
					} else {
						readIndex += skipping;
						String obs = String.valueOf(variation.getObs()).toUpperCase();
						String readObs = String.valueOf(readSeq.charAt(readIndex )).toUpperCase();
						if (readObs.contentEquals(obs)){
							observed = true;
							baseQuality = sr.getBaseQualities()[readIndex];
						}
						break;
					}
				}
			}
			
			if (mappingQuality >= minMappingQuality){
				goodReads ++;
			}
			
			if (observed){
				//LB.debug("observed");
				varObs ++;
				if (mappingQuality >= minMappingQuality && 
						baseQuality >= minBaseQuality){
					goodVarObs ++;
				}
				maxVarObsMappingQual = Utils.max2(mappingQuality, maxVarObsMappingQual);
				maxVarObsBaseQual = Utils.max2(baseQuality, maxVarObsBaseQual);
			}
		}
		return new VariationObservationRecord(variation, records.size(), varObs, goodReads, goodVarObs, 
				maxVarObsMappingQual, maxVarObsBaseQual);
		
	}

	//skip the insertions to get to the variation location in the reference
	@SuppressWarnings("unused")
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


	private static AlignmentRecord nullAlignmentRecord(String chr, int start, int end) {
		 
		return new AlignmentRecord(start, chr, getReference(chr, start, end), 
				new ArrayList <String> (), new ArrayList <Integer> (),new ArrayList <Integer> (), new ArrayList <Boolean> ());
	}

	private static AlignmentRecord TrimAlignmentRecord(int start, int end,
			int refStart, String chr, String reference,
			ArrayList<String> aligns, ArrayList<Integer> mappingQuality, ArrayList<Integer> baseQuality, ArrayList <Boolean> hasIndels) {
		
		int skip = start - refStart;
		int alignStart = 0;
		int k = 0;
		for (; k < skip && alignStart < reference.length(); alignStart++) {
			if (reference.charAt(alignStart) != BAMBrowser.INS_MARKER){
				// ESCA-JAVA0119:
				k ++;
			}
		}
		
		if (k < skip) {
			//the indel is beyond the alignment range, thus no alignment information can be computed.
			return nullAlignmentRecord(chr, start, end);
		}

		skip = end - refStart;
		int alignEnd = 0;
		for (k = 0; k < skip && alignEnd < reference.length(); alignEnd++) {
			if (reference.charAt(alignEnd ) != BAMBrowser.INS_MARKER){
				// ESCA-JAVA0119:
				k ++;
			}
		}

		if (alignEnd >=  reference.length()) {
			//the indel continues beyond the alignment range.
			alignEnd = reference.length() - 1;
		}

		String trimRef = reference.substring(alignStart, alignEnd + 1);
		ArrayList <String> trimAligns = new ArrayList <String> ();
		ArrayList <Integer> trimMappingQual = new ArrayList <Integer> ();
		ArrayList <Integer> trimBaseQual = new ArrayList <Integer> ();
		ArrayList <Boolean> trimHasIndels= new ArrayList <Boolean> ();
		
		int i = 0;
		for (String al:aligns){
			if (al.length() <= alignStart) {
				//this read does not cover the alignment region
				i++;
				continue;
			}
			String trim = al.substring(alignStart, Utils.min2(alignEnd + 1, al.length()));
			if (isEmpty(trim)){
				i ++ ;
				continue;
			}
			trim += Utils.repeatString(" ", alignEnd + 1 - al.length());
			trimAligns.add(trim);
			trimMappingQual.add(mappingQuality.get(i));
			trimBaseQual.add(baseQuality.get(i));
			trimHasIndels.add(hasIndels.get(i));
			
			i++;
		}
		return new AlignmentRecord(start, chr, trimRef, trimAligns, trimMappingQual, trimBaseQual, trimHasIndels);
	}

	private static boolean isEmpty(String trim) {
		for (char c:trim.toCharArray()){
			if (c != EMPTY_MARKER) {
				return false;
			}
		}
		return true;
	}

	private static int numNonInsertBases(String reference, int i) {
		int j = 0, k=0;
		while (j < i || reference.charAt(k) == INS_MARKER){
			if (reference.charAt(k) != INS_MARKER) {
				j ++;
			}
			k++;
		}
		return k;
	}

	private static String getReference(String chr, int start, int end) {
		return genomeItr.substringFast(chr, start, end);
	}

	private static String padString(int length, String pad) {
		String str = "";
		for (int i=0; i<length; i++){
			str += pad;
		}
		return str;
	}


	public ArrayList <BaseInfo> getBaseInfo(String chr, int pos) {

		if (pos < 1 || genomeItr.getChromosomeLength(chr) <= pos){
			LB.error("query out of chromosome range " + genomeItr.getChromosomeLength(chr));
			return null;
		}
		CloseableIterator <SAMRecord>  it = null;
		try{
			it = samReader.query(chr, pos, pos+1, false);
		} catch (Exception e){ 
			return null;
		}
		ArrayList <SAMRecord> records = new ArrayList <SAMRecord> ();
		// ESCA-JAVA0254:
		while (it.hasNext()){
			SAMRecord sr = null;
			try{
				sr = it.next();
			} catch (Exception e){ 
				continue;
			}
			if (sr.getCigar().getCigarElements().size() == 0 || sr.getAlignmentEnd() == 0){
				continue;
			}
			//reads that are aligned over a span of a region with a gap in between.
			if (sr.getAlignmentEnd() - sr.getAlignmentStart() + 1 > MAX_READ_LENGTH){
				continue;
			}
			if (sr.getAlignmentStart() > pos || sr.getAlignmentEnd() < pos){
				//this read does not overlap the target region
				continue;
			}

			records.add(sr);
		}
		it.close();
		if (records.size() == 0){
			return null;
		}
		ArrayList <BaseInfo> results = new ArrayList <BaseInfo> ();
		for (SAMRecord sr : records){

			byte [] baseQualByte = sr.getBaseQualities();
			String curRead = sr.getReadString();
			int readIndex = 0;			
			int curPos = sr.getAlignmentStart() ;
			for (CigarElement ce : sr.getCigar().getCigarElements()){
				int len = ce.getLength();
				if (ce.getOperator() == CigarOperator.M){
					if (curPos + len >= pos){
						//the snp is within the current matched block
						char base = curRead.charAt(readIndex + pos - curPos);
						int baseQual = Integer.valueOf(baseQualByte[readIndex + pos - curPos]);
						int mappingQual = sr.getMappingQuality();
						results.add(new BaseInfo (base, baseQual, mappingQual));
						break;
					} else {
						//the snp is past the current matched block
						curPos += len;
						readIndex += len;
					}

				} else if (ce.getOperator() == CigarOperator.I){
					readIndex += len;
				} else if (ce.getOperator() == CigarOperator.D || ce.getOperator() == CigarOperator.P){
					if (curPos + len >= pos){
						//the snp is within the current matched block
						char base = DEL_MARKER;
						int baseQual = 0;
						int mappingQual = sr.getMappingQuality();
						results.add(new BaseInfo (base, baseQual, mappingQual));
						break;
					} else {
						//the snp is past the current matched block
						curPos += len;
					}
				} else if (ce.getOperator() == CigarOperator.S){
					readIndex += len;
				} else if (ce.getOperator() == CigarOperator.H){
					
				} else if (ce.getOperator() == CigarOperator.N){
					if (curPos + len >= pos){
						//the snp is within the current matched block
						char base = N_MARKER;
						int baseQual = Integer.valueOf(baseQualByte[readIndex + pos - curPos]);
						int mappingQual = sr.getMappingQuality();
						results.add(new BaseInfo (base, baseQual, mappingQual));
						break;
					} else {
						//the snp is past the current matched block
						curPos += len;
					}

				}
			}
		}

		return results;
	}

	/**
	 * returns the coverage at the genomic locations in chromosome:start-end
	 * @param chromosome
	 * @param start
	 * @param end
	 * @return
	 */
	public short[] getCoverage(String chromosome, int start, int end) {
		
		short [] coverage = new short [end - start + 1];
		
		for (int i=0; i<coverage.length; i++){
			coverage [i] = 0;
		}
		
		CloseableIterator <SAMRecord>  it = null;
		// ESCA-JAVA0166:
		try{
			it = samReader.query(chromosome, start, end, false);
		} catch (Exception e){ 
			return null;
		}
		while (it.hasNext()){
			SAMRecord sr = null;
			// ESCA-JAVA0166:
			try{
				sr = it.next();
			} catch (Exception e){ 
				continue;
			}
			if (sr.getCigar().getCigarElements().size() == 0 || sr.getAlignmentEnd() == 0){
				continue;
			}
			ArrayList <Tuple <Integer, Integer>> splitReadStartEnd = getSplitReadStartEnd(sr);
			
			for (Tuple <Integer, Integer> readStartEnd:splitReadStartEnd) {
				if (readStartEnd.get_first() > end || readStartEnd.get_second() < start) {
					//read not overlapping the region.
					continue;
				}

				int startIndex = Utils.max2(0, readStartEnd.get_first()- start);
				int endIndex = Utils.min2(end-start, readStartEnd.get_second()- start);

				for (int i=startIndex; i<=endIndex; i++){
					coverage[i] ++;
				}
			}
			
		}
		it.close();
		
		return coverage;
	}

	
	/**
	 * returns the average coverage in the genomic range in chromosome:start-end
	 * @param chromosome
	 * @param start
	 * @param end
	 * @return
	 */
	public float getAverageCoverage(String chromosome, int start, int end) {
		
		
		CloseableIterator <SAMRecord>  it = null;
		// ESCA-JAVA0166:
		try{
			it = samReader.query(chromosome, start, end, false);
		} catch (Exception e){ 
			return (float) -1.0;
		}
		ArrayList <Tuple <Integer, Boolean>> startEnds = new ArrayList <Tuple <Integer, Boolean>> ();
		
		while (it.hasNext()){
			SAMRecord sr = null;
			// ESCA-JAVA0166:
			try{
				sr = it.next();
			} catch (Exception e){ 
				continue;
			}
			if (sr.getCigar().getCigarElements().size() == 0 || sr.getAlignmentEnd() == 0){
				continue;
			}
			ArrayList <Tuple <Integer, Integer>> splitReadStartEnd = getSplitReadStartEnd(sr);
			
			for (Tuple <Integer, Integer> readStartEnd:splitReadStartEnd) {
				if (readStartEnd.get_first() > end || readStartEnd.get_second() < start) {
					//read not overlapping the region.
					continue;
				}

				startEnds.add(new Tuple <Integer, Boolean> (readStartEnd.get_first(), true)); //this the start of a read;
				startEnds.add(new Tuple <Integer, Boolean> (readStartEnd.get_second(), false)); //this the end of a read;				
			}
		}
		it.close();
		Collections.sort(startEnds, Utils.ORDER_TUPLE_INTEGER_BOOLEAN);
		int sumCoverage = 0;
		int curCoverage = 0;
		int lastPoint = startEnds.get(0).get_first();
		boolean firstReadMet = false;
		for (Tuple <Integer, Boolean> t:startEnds){
			
			if (t.get_first() >= start && !firstReadMet){
				//first read that crosses start of the region is seen. The sumCoverage should start adding beyond this point
				firstReadMet = true;
				sumCoverage = 0;
				lastPoint = start;
			}
			sumCoverage += (t.get_first() - lastPoint) * curCoverage;
			lastPoint = t.get_first();
			if (t.get_second()){ //if this is a start;
				//add last coverage sum
				curCoverage ++;			
			} else {
				curCoverage --;
			}
		}
		return sumCoverage / (float)(end - start + 1);
	}

	public static ArrayList<Tuple<Integer, Integer>> getSplitReadStartEnd(SAMRecord sr) {
		ArrayList<Tuple<Integer, Integer>> res = new ArrayList<Tuple<Integer, Integer>> ();
		
		int curStart = sr.getAlignmentStart();
		int curEnd = sr.getAlignmentStart();

		for (CigarElement ce : sr.getCigar().getCigarElements()){
			int len = ce.getLength();
			//LB.debug(curAlign);
			if (ce.getOperator() == CigarOperator.N ){
				res.add(new Tuple <Integer, Integer> (curStart, curEnd));
				curStart = curEnd + len;
				curEnd = curStart;
			}
			else if (ce.getOperator() == CigarOperator.I ){
				
			} else {
				curEnd += len;
			}
		}
		if (res.size() == 0){
			res.add(new Tuple <Integer, Integer> (sr.getAlignmentStart(), sr.getAlignmentEnd()));
		} else {
			res.add(new Tuple <Integer, Integer> (curStart, curEnd));
		}
		return res;
	}

	
	public static boolean testBamFile(Log_Buffer lob, String bamFile, String bamIndex, String genomePath, String constantFile) {

		BAMBrowser b = BAMBrowser.getInstance(lob, bamFile, bamIndex, genomePath, constantFile);

		if (b != null){
			Random g = new Random();
			// ESCA-JAVA0076: query 10 random locations in chromosome 1.
			for (int i=0; i<1; i++){
				//testing the bam file.
				int pos = g.nextInt(1000000) + 1000;
				// ESCA-JAVA0076:
				if (b.getAlignments("1", pos, pos+10, pos, pos+10) == null){
					return false;
				}
			}
			return true;
		} else {
			return false;
		}
	}


	/**
	 * return reference and a list of reads along with their mapping qualities. 
	 * include only the reads that are within targetStart and targetEnd
	 * @param chr
	 * @param start
	 * @param end
	 * @param targetStart
	 * @param targetEnd
	 * @return Tuple <snp_coverage, non_snp_coverage>
	 */

	public Tuple <Integer, Integer>  getSNP_NonSnpCoverage(String chr, int snpPos, char obs) {

		CloseableIterator <SAMRecord>  it = null;
		try{
			it = samReader.query(chr, snpPos, snpPos, false);
		} catch (Exception e){
			return null;
		}
		// ESCA-JAVA0254:
		Tuple <Integer, Integer> res = new Tuple <Integer, Integer> (0, 0);
		boolean recordFound = false;
		int coverage = 0;
		while (it.hasNext()){
			SAMRecord sr = null;
			try{
				sr = it.next();
			} catch (Exception e){ 
				continue;
			}
			if (sr.getCigar().getCigarElements().size() == 0 || sr.getAlignmentEnd() == 0){
				continue;
			}
			if (sr.getAlignmentStart() > snpPos || sr.getAlignmentEnd() < snpPos){
				//this read does not overlap the target region
				continue;
			}
			if (sr.getAlignmentEnd() - sr.getAlignmentStart() + 1 > MAX_READ_LENGTH){
				continue;
			}
			coverage ++;
			if (coverage >= MAX_COVERAGE){
				break;
			}
			recordFound = true;
			Tuple <Integer, Integer> curCoverage = getSNP_NonSNPeCoverageForSingleRecord(sr, snpPos, obs);
			if (curCoverage != null){
				res.set_first(res.get_first() + curCoverage.get_first());
				res.set_second(res.get_second() + curCoverage.get_second());
			}
		}
		it.close();
		if (!recordFound || coverage > MAX_COVERAGE){
			return new Tuple <Integer, Integer> (-1,-1);
		}
		return res;
	}

	/**
	 * return Tuple <snp_coverage, non_snp_coverage> where snp_coverage (non_snp_coverage) is 1 if read base at snpPos is (not) equal to obs and 0 otherwise. 
	 * @param sr
	 * @param snpPos
	 * @param obs
	 * @return
	 */
	private Tuple<Integer, Integer> getSNP_NonSNPeCoverageForSingleRecord(SAMRecord sr, int snpPos, char obs) {
		int skip = snpPos - sr.getAlignmentStart();
		if (skip < 0 ){
			return null;
		}
		int snpPosInRead = 0;
		for (CigarElement ce : sr.getCigar().getCigarElements()){
			if (ce.getOperator() == CigarOperator.S){
				skip += ce.getLength();
				continue;
			}
			if (skip <=0){
				break;
			}
			if (ce.getOperator() == CigarOperator.M){
				if (skip < ce.getLength()){
					snpPosInRead += skip;
					skip = 0;
				} else {
					snpPosInRead += ce.getLength();
					skip -= ce.getLength();
				}
			} else if (ce.getOperator() == CigarOperator.I){
				snpPosInRead += ce.getLength();
			} else if (ce.getOperator() == CigarOperator.D || ce.getOperator() == CigarOperator.N){
				if (skip < ce.getLength()){
					skip = 0;
					snpPosInRead = -1; //the base at snpPos does not exist in current read
				} else {
					skip -= ce.getLength();
				}
			}
		}
		if (snpPosInRead < 0){
			return null;
		}
		String readStr = sr.getReadString();
		if(snpPosInRead >= readStr.length()){
			LB.error("error in read process");
			LB.die();
		}
		if (readStr.charAt(snpPosInRead) == obs){
			return new Tuple <Integer, Integer> (1, 0); 
		}
		return new Tuple <Integer, Integer> (0, 1);
	}

	public static void main(String [] args) {
		// ESCA-JAVA0179:
		Log_Buffer LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		int start = 209315141;
		int end = start + 10;
		String chr = "1";
		String fname = "/projects/1000genomes/pilot_data/data/NA18940/alignment/NA18940.SLX.maq.SRP000031.2009_08.bam";
		String index = "/projects/1000genomes/pilot_data/data/NA18940/alignment/NA18940.SLX.maq.SRP000031.2009_08.bam.bai";
		
		//fname = "/projects/analysis/analysis6//A03290/meta_bwa/A03290_8_lanes_dupsFlagged.bam";
		//index = "/projects/analysis/analysis6//A03290/meta_bwa/A03290_8_lanes_dupsFlagged.bam.bai";
		String genomePath = "/projects/alirezak_prj/genomes/hg18";
		String constantFile = "/home/alirezak/workspaces/workspace/Vancouver_Package/lib/constants_hg19.conf";
		BAMBrowser p = BAMBrowser.getInstance(LB, fname, index, genomePath, constantFile);
		chr = "19";
		start = 47129298;
		end = 47129298;
		if (p != null){
			// ESCA-JAVA0076:
			AlignmentRecord res1 = p.getAlignments(chr, start, end + 50, start, end );
			LB.debug(res1.toString());		
			LB.debug(p.getSNP_NonSnpCoverage(chr, start, 'C').toString());
			
		} else {
			LB.debug("cannot initialize bamBrowser");
		}
		LB.die();
	}
}
