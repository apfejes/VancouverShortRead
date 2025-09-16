package src.projects.MutationAnalysis.objects;


/**
 * specifies a genomic coordinate (i.e. chromosome, start, end)
 * @author alirezak
 * @version 1.0
 */

public class GenomeCoordinate {
	private String chr;
	private int start;
	private int end;
	
	public GenomeCoordinate(String chr, int start, int end){
		chr = chr.toUpperCase();
		if (chr.startsWith("CHR")){
			chr = chr.substring(3);
		}
		this.chr = chr;
		this.start = start;
		this.end = end;
	}
	
	public int getStart(){
		return start;
	}
	
	public int getEnd(){
		return end;
	}
	
	public String getChromosome(){
		return chr;
	}


	public void setStart(int start){
		this.start = start;
	}
	
	public void setEnd(int end){
		this.end = end;
	}
	
	public void setChromosome(String chr){
		chr = chr.toUpperCase();
		if (chr.startsWith("CHR")){
			chr = chr.substring(3);
		}
		this.chr = chr;
	}


	public String toString(){
		return chr+":"+start+"-"+end;
	}

	public boolean overlaps(GenomeCoordinate gc) {
		if (!chr.contentEquals(gc.getChromosome())){
			return false;
		}
		if (gc.getEnd() >= start && gc.getStart() <= end){
			return true;
		}
		return false;
	}
	
	public int compareToStart(GenomeCoordinate gc){
		int c = this.getChromosome().compareTo(gc.getChromosome());
		if (c != 0){
			return c;
		}
		return this.getStart() - gc.getStart();
	}
	
	public int compareToEnd(GenomeCoordinate gc){
		int c = this.getChromosome().compareTo(gc.getChromosome());
		if (c != 0){
			return c;
		}
		return this.getEnd() - gc.getEnd();
	}

}
