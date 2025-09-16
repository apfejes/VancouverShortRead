package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;

/**
 * alignment record that holds the mapping contents of a genomic range.  
 * @author alirezak
 * @version 1.0
 * 
 * 
 */

public class AlignmentRecord{
	private int start;
	private String chromosome;
	private String reference;
	private ArrayList <String> alignments;
	private ArrayList <Integer> mappingQuality;
	private ArrayList <Integer> baseQuality;
	private ArrayList <Boolean> hasIndels;
	
	public AlignmentRecord (int start, String chromosome, String reference, ArrayList <String> alignments, 
			ArrayList <Integer> mappingQuality, ArrayList <Integer> baseQuality, ArrayList <Boolean> hasIndels) {
		
		this.start = start;
		this.chromosome = chromosome;
		this.reference = reference;
		// ESCA-JAVA0256:
		this.alignments = alignments;
		this.mappingQuality = mappingQuality;
		this.baseQuality = baseQuality; //average base quality of each read
		this.hasIndels = hasIndels;
	}
	
	public int getStart() {return start;}
	public String getChromosome() {return chromosome;}
	public String getRerence() {return reference;}
	public ArrayList <String> getAlignments() {// ESCA-JAVA0259:
				return alignments;}

	public ArrayList <Integer> getMappingQuality() {// ESCA-JAVA0259:
		return mappingQuality;}

	public ArrayList <Integer> getBaseQuality() {// ESCA-JAVA0259:
		return baseQuality;}
	public ArrayList <Boolean> getHasIndels() {// ESCA-JAVA0259:
		return hasIndels;}

	public String toString(){
		String s = "chr:" + chromosome + "\tstart:" + start + "\n"; 
		s += reference  + "\n";
		int i = 0;
		if (alignments != null && mappingQuality != null){
			for (String t:alignments) {
				s += t + "\t" + mappingQuality.get(i) + "\t" + baseQuality.get(i) + "\t" + hasIndels.get(i) + "\n";
				i++;

			}
		}
		return s;
	}
}


