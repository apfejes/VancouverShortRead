package src.projects.MutationAnalysis.objects;
import java.util.ArrayList;
import java.util.Comparator;

/**
 * 
 * @author alirezak
 * @version 1.0
 */
public class Transcript {
	
	private String geneName; 
	private String chromosome;
	private int start;
	private int end;
	private boolean strand;

	public Transcript(String geneName, String chromosome, int start, int end, boolean strand){
		this.geneName = geneName;
		this.chromosome = chromosome;
		this.start = start;
		this.end = end;
		this.strand = strand;
	}
	
	public String getGeneName(){ 
		return geneName;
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
	public boolean getStrand(){ 
		return strand;
	}
	
	public static String header(){
		return "geneName\tchromosome:start-end\tstrand";
	}
	
	public String toString(){
		String s = "-";
		if (strand){
			s = "+";
		}
		return geneName + "\t" + chromosome + ":" + start + "-" + end  + "\t" + s;
	}
	
	public int compareToStart(Transcript tx){
		int c = this.getChromosome().compareTo(tx.getChromosome());
		if (c != 0){
			return c;
		}
		return this.getStart() - tx.getStart();
	}
	
	public int compareToEnd(Transcript tx){
		int c = this.getChromosome().compareTo(tx.getChromosome());
		if (c != 0){
			return c;
		}
		return this.getEnd() - tx.getEnd();
	}

	public static final Comparator< Transcript> ORDER_TRANSCRIPT_START=
		new Comparator<Transcript>() {
		public int compare(Transcript e1, 
				Transcript e2) {
			return e1.compareToStart(e2);
		}
	};

	public static final Comparator< Transcript> ORDER_TRANSCRIPT_END=
		new Comparator<Transcript>() {
		public int compare(Transcript e1, 
				Transcript e2) {
			return e1.compareToEnd(e2);
		}
	};

	public boolean overlaps(Transcript tx) {
		if (!chromosome.contentEquals(tx.getChromosome())){
			return false;
		}
		if (tx.getEnd() >= start && tx.getStart() <= end){
			return true;
		}
		return false;
	}

	/**
	 * Assuming the transcripts are sorted (asc) by the start position find the largest index that is smaller than x.
	 * @param transcripts
	 * @param x
	 * @return
	 */
	public static int findLargestIndexLessThanX(ArrayList<Transcript> transcripts,
			Transcript x) {
		
		int top = 0, bot = transcripts.size() - 1;
		int mid = 0;
		
		while (top <= bot){
			mid = (top + bot)/2;
			if (transcripts.get(mid).compareToStart(x) == 0){
				break;
			} else 	if (transcripts.get(mid).compareToStart(x) < 0){
				top = mid + 1;
			} else {
				bot = mid - 1;
			}
		}
		while (transcripts.get(mid).compareToStart(x) > 0 && mid != 0){
			mid --;
		}
		return mid;
	}

	/**
	 * Assuming the transcripts are sorted (asc) by the start position find the smallest index that is larger than x.
	 * @param transcripts
	 * @param x
	 * @return
	 */
	public static int findSmallestIndexNoLessThanX(ArrayList<Transcript> transcripts,
			int x) {
		
		int top = 0, bot = transcripts.size() - 1;
		int mid = 0;
		
		while (top <= bot){
			mid = (top + bot)/2;
			if (transcripts.get(mid).getStart() == x){
				break;
			} else 	if (transcripts.get(mid).getStart() < x){
				top = mid + 1;
			} else {
				bot = mid - 1;
			}
		}
		
		while (transcripts.get(mid).getStart() < x && mid != transcripts.size() - 1){
			mid ++;
		}
		return mid;
	}

}
