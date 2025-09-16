package src.projects.MutationAnalysis.objects;

/**
 * Record holding the information for a Variation (SNV or Indel) 
 * @author alirezak
 * @version 1.0
 *
 */

public class Variation implements Comparable<Variation> {
	private int id;
	private char type;
	private String chromosome;
	private int start;
	private int end;
	private int length;
	private String observed;
	private String canonical;
	public static final char INSERTION = 'I';	
	public static final char DELETION = 'D';
	public static final char SNP = 'S';

	public Variation (int id, char type, String chr, int start, int end, int length, String obs, String can) {
		this.id = id;
		this.type = type;
		this.chromosome = chr;
		this.start = start;
		this.end = end;
		this.length = length;
		this.observed = obs;
		this.canonical= can;
	}

	public int getId(){
		return id;
	}

	public char getType (){
		return type;
	}
	public String getChromosome(){
		return chromosome;
	}
	public int getStart(){
		return start;
	}
	public int getEnd(){
		return end;
	}
	public int getLength(){
		return length;
	}
	public String getObserved(){
		return observed;
	}
	public String getCanonical(){
		return canonical;
	}

	public int compareTo(Variation o) {
		int c = this.chromosome.compareTo(o.chromosome);
		if (c != 0){
			return c;
		}
		return this.start - o.start;
	}

	public int compareToEnd(Variation o) {
		int c = this.chromosome.compareTo(o.chromosome);
		if (c != 0){
			return c;
		}
		return this.end - o.end;
	}

	public final String toKey() {
		return this.type + "\t" + this.chromosome + "\t" + this.start + "\t" + this.end + "\t" + 
		this.observed + "\t" + this.canonical;
	}

}
