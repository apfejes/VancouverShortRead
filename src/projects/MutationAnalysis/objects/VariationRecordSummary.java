package src.projects.MutationAnalysis.objects;
/**
 * 
 * @author alirezak
 * @version 1.0
 */
public class VariationRecordSummary implements Comparable<VariationRecordSummary> {
	
	static final int BLANK_INT = -1;

	String chr = null;
	int start_region = BLANK_INT;
	int end_region = BLANK_INT;
	int position = BLANK_INT;
	int length = BLANK_INT;
	String sequence = "";
	int id = -1;
		
		
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param chr
	 * @param pos
	 * @param start
	 * @param end
	 * @param length
	 * @param seq
	 * @param id
	 */
	public VariationRecordSummary(String chr, int start, int end, int pos, int length, String seq, int id) {
		this.chr = chr;
		this.position = pos;
		this.start_region = start;
		this.end_region = end;
		this.length = length;
		this.sequence = seq;
		this.id = id;	
	}
	
	public VariationRecordSummary copyVariation() {
		VariationRecordSummary B = new VariationRecordSummary(
						this.chr,
						this.start_region,
						this.end_region,
						this.position,
						this.length,
						this.sequence,
						this.id);
		return B;
	}
	
	public void set_position(int A) {
		this.position = A;
	}
	
	public int get_id() {
		return this.id;
	}
	
	
	public String toString() {
		return this.id + "\t" + this.chr + "\t" + this.start_region + "\t" + this.end_region + "\t" + 
		this.position + "\t" + this.length + "\t" + this.sequence;
	}
	
	
	
	public int compareTo(VariationRecordSummary o) {
		int t = chr.compareTo(o.chr);
		if (t != 0) {
			return t;
		} else {
			return this.position - o.position;	
		}
	}
	
	/**
	 * get chromosome - accessor function;
	 * @return 
	 */
	public final String getChromosome() {
		return this.chr;
	}

	/**
	 * get start - accessor function;
	 * @return
	 */
	public final int getStart() {
		return this.start_region;
	}

	/**
	 * get end - accessor function;
	 * @return
	 */
	public final int getEnd() {
		return this.end_region;
	}


	/**
	 * get length - accessor function;
	 * @return
	 */
	public final int getLength() {
		return this.length;
	}
	
	public final String getSequence() {
		return this.sequence;
	}

	
	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int getPosition() {
		return this.position;
	}
	
	/**
	 * get total - accessor function;
	 * @return
	 */
	
	 
	/**
	 * subtract Y from current position
	 * @param Y
	 */
	public final void addto_position(int Y) {
		this.position += Y;
	}
	
}