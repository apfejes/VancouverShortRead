package src.projects.VariationDatabase.objects;

// ESCA-JAVA0100:
/**
 * @version $Revision: 3069 $
 * @author 
 */
public class SNPObsRecord implements Comparable<SNPObsRecord > {
	
	static final int BLANK_INT = -1;
	
	String chr = null;
	int position = BLANK_INT;
	char alternative = ' ';
	char cannonical = ' ';
	int variationObs = BLANK_INT;
	int canonicalObs = BLANK_INT;
	int cancerObs = BLANK_INT;
	int normalObs = BLANK_INT;
	String libName = "";
	int id = -1;
		
	/**
	 * 
	 * @param chr
	 * @param pos
	 * @param alt
	 * @param cannon
	 * @param variationObs
	 * @param canonicalObs
	 * @param cancerObs
	 * @param normalObs
	 * @param libName
	 * @param id
	 */
	public SNPObsRecord (String chr, int pos, char alt, char cannon, int variationObs, 
							int canonicalObs, int cancerObs, int normalObs, String libName, int id) {
		this.chr = chr;
		this.position = pos;
		this.alternative = alt;
		this.cannonical = cannon;
		this.variationObs = variationObs;
		this.canonicalObs = canonicalObs;
		this.cancerObs = cancerObs;
		this.normalObs = normalObs;
		this.libName = libName;
		this.id = id;	
	}
	
	public SNPObsRecord copy_snp() {
		SNPObsRecord B = new SNPObsRecord (
						this.chr,
						this.position,
						this.alternative,
						this.cannonical,
						this.variationObs,
						this.canonicalObs,
						this.cancerObs,
						this.normalObs,
						this.libName,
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
		return this.id + "\t" + this.chr + "\t" + this.position + "\t" + this.alternative + "\t" + this.cannonical +
		"\t" + this.variationObs + "\t" + canonicalObs + 
		"\t" + this.cancerObs + "\t" + this.normalObs + "\t" + this.libName;
	}
	
	public int compareTo(SNPObsRecord  o) {
		int t = libName.compareTo(o.libName);
		if (t != 0) {
			return t;
		} else if (chr.compareTo(o.chr) != 0) {
			return chr.compareTo(o.chr);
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
	 * get base - accessor function;
	 * @return
	 */
	public final char getAlternative() {
		return this.alternative;
	}
	
	public final char getCannonical() {
		return this.cannonical;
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
	 * @return
	 */

	public final int getVariationObs() {
		return variationObs;
	}
	
	public final int getCanonicalObs() {
		return canonicalObs;
	}

	public final int getCancerObs() {
		return cancerObs;
	}
	
	public final int getNormalObs() {
		return normalObs;
	}
	
	public final String getLibName () {
		return libName;
	}
	public final void addto_position(int Y) {
		this.position += Y;
	}
	
}