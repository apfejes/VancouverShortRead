package src.projects.VariationDatabase.objects;

// ESCA-JAVA0100:
/**
 * @version $Revision: 3069 $
 * @author 
 */
public class SNPRecord implements Comparable<SNPRecord> {
	
	static final int BLANK_INT = -1;

	String chr = null;
	int position = BLANK_INT;
	char alternative = ' ';
	char cannonical = ' ';
	int id = -1;
		
		
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param chr
	 * @param pos
	 * @param alt
	 * @param cannon
	 * @param id
	 */
	public SNPRecord(String chr, int pos, char alt, char cannon, int id) {
		this.chr = chr;
		this.position = pos;
		this.alternative = alt;
		this.cannonical = cannon;
		this.id = id;	
	}
	
	public SNPRecord copy_snp() {
		SNPRecord B = new SNPRecord(
						this.chr,
						this.position,
						this.alternative,
						this.cannonical,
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
		return this.id + "\t" + this.chr + "\t" + this.position + "\t" + this.alternative + "\t" + this.cannonical;
	}
	
	
	
	public int compareTo(SNPRecord o) {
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
	public final String get_chromosome() {
		return this.chr;
	}
	
	/**
	 * get base - accessor function;
	 * @return
	 */
	public final char get_new_base() {
		return this.alternative;
	}
	
	public final char get_snp_cannonical() {
		return this.cannonical;
	}

	
	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int get_position() {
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