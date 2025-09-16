package src.lib.objects;

// ESCA-JAVA0136: ignore too many methods warning.
// ESCA-JAVA0100:
/**
 * @version $Revision: 3057 $
 * @author 
 */
public class Variation implements Comparable<Variation> {
	
	static final int BLANK_INT = -1;
	/** Character representation  for Insertion */
	public static final char INSERTION = 'I';
	/** Character representation  for Deletion*/
	public static final char DELETION = 'D';
	/** Character representation  for SNP */
	public static final char SNP = 'S';
	
	private char type;
	private String chr;
	private int start;
	private int end;
	private int length;
	private String observed;
	private String reference;
	private int position = BLANK_INT;
	private int coverageVariation = BLANK_INT;
	int coverageRef = BLANK_INT;
	int coverageTotal = BLANK_INT;
	int misc = BLANK_INT;
	double quality = 0d;
	/** Hetrozygous -1 is uncalled, 0 is homozygous, 1 is heterozygous; */
	int hetrozygous = -1;
	//String id = null;
	int id = -1;
	int cancerCount = 0;
	int normalCount = 0;
	int alignerId = -1;


	
		
		
	// ESCA-JAVA0138:
	/**
	 * @param type
	 * @param chr
	 * @param start
	 * @param end
	 * @param length
	 * @param pos
	 * @param observed
	 * @param reference
	 * @param obsVar
	 * @param obsRef
	 * @param total
	 * @param misc
	 * @param quality
	 * @param hetrozygous		Hetrozygous: -1 is uncalled, 0 is false (homozygous), 1 is true (heterozygous); 
	 * @param id
	 * @param cancerCount
	 * @param normalCount
	 * @param alignerId
	 * 
	 */
	public Variation(char type, String chr, int start, int end, int length, int pos, String observed, 
			String reference, int obsVar, int obsRef, int total, int misc, double quality, int hetrozygous, int id, 
			int cancerCount, int normalCount, int alignerId) {
		
		this.type = type;
		this.chr = chr;
		this.start = start;
		this.end = end;
		this.length = length;
		this.position = pos;
		this.observed = observed;
		this.reference = reference;
		this.coverageVariation = obsVar;
		this.coverageRef = obsRef;
		this.coverageTotal = total;
		this.misc = misc;
		this.quality = quality;
		this.hetrozygous = hetrozygous;
		this.id = id;	
		this.cancerCount = cancerCount;
		this.normalCount = normalCount;
		this.alignerId = alignerId;
		
	}
	
	public Variation copyVariation() {
		Variation B = new Variation(
						this.type,
						this.chr,
						this.start, 
						this.end, 
						this.length,
						this.position,
						this.observed,
						this.reference,
						this.coverageVariation,
						this.coverageRef,
						this.coverageTotal, 
						this.misc,
						this.quality,
						this.hetrozygous,
						this.id,
						this.cancerCount,
						this.normalCount,
						this.alignerId);
		return B;
	}
	
	public void setPosition(int A) {
		this.position = A;
	}
	
	public int getId() {
		return this.id;
	}
	
	
	public int compareTo(Variation o) {
		return this.position - o.position;
	}
	
	/**
	 * get type - accessor function;
	 * @return 
	 */
	public final char getType() {
		return this.type;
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
	public final String getVariationObserved() {
		return this.observed;
	}
	
	public final String getVariationReference() {
		return this.reference;
	}
	
	public final int getHetrozygous() {
		return this.hetrozygous;
	}
	
	
	/**
	 * get misc value - accessor function;
	 * @return
	 */
	public final int getMiscValue() {
		return this.misc;
	}
	
	/**
	 * get quality value - accessor function;
	 * @return
	 */
	public final double getQuality() {
		return this.quality;
	}
	
	
	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int getPosition() {
		return this.position;
	}

	/**
	 * get start - accessor function;
	 * @return
	 */
	public final int getStart() {
		return this.start;
	}

	/**
	 * get end - accessor function;
	 * @return
	 */
	public final int getEnd() {
		return this.end;
	}

	/**
	 * get length - accessor function;
	 * @return
	 */
	public final int getLength() {
		return this.length;
	}

	/**
	 * get observed - accessor function;
	 * @return
	 */
	public final String getObserved() {
		return this.observed;
	}

	/**
	 * get reference - accessor function;
	 * @return
	 */
	public final String getReference() {
		return this.reference;
	}

	/**
	 * get total - accessor function;
	 * @return
	 */
	public final int getTotalCoverage() {
		return this.coverageTotal;
	}

	/**
	 * get count - accessor function;
	 * @return
	 */
	 public final int getCoverageVariation() {
		return this.coverageVariation;
	}
	
	/**
	 * get count - accessor function;
	 * @return
	 */
	public final int getCoverageRef() {
		return this.coverageRef;
	}
	 
	/**
	 * subtract Y from current position
	 * @param Y
	 */
	public final void addtoPosition(int Y) {
		this.position += Y;
	}
	
	/**
	 * set value of Variation.misc property
	 * @param Y
	 */
	public final void setMiscValue(int Y) {
		this.misc = Y;
	}

	/**
	 * set value of alignerId property
	 * @param Y
	 */
	public final void setAlignerId(int Y) {
		this.alignerId = Y;
	}
	
	/**
	 * get alignerId - accessor function;
	 * @return
	 */
	public final int getAlignerId() {
		return this.alignerId;
	}
	 
	
	
	/**
	 * @return String representation of the Variation object.
	 */
	public final String toString() {
		return this.id + "\t" + this.chr + "\t" + this.position + "\t" + 
		this.observed + "\t" + this.reference + "\t" + 
		this.coverageVariation + "\t" + this.coverageRef + "\t" +
		this.cancerCount + "\t" + this.normalCount;
	}
	
	
	
	/**
	 * Warning - this function is also being used by PSQL_Variation_Insert - do not
	 * change the order without changing the corresponding fields elsewhere.
	 * @return String representation of the Variation object.
	 */
	public final String toKey() {
		return this.chr + "\t" + this.position + "\t" + 
		this.observed + "\t" + this.reference;
	}
	
	

	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int getCancerCount() {
		return this.cancerCount;
	}

	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int getNormalCount() {
		return this.normalCount;
	}
	
}