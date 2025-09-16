package src.lib.objects;

// ESCA-JAVA0136: ignore too many functions warning
// ESCA-JAVA0100:
/**
 * @version $Revision: 3658 $
 * @author 
 */
public class Indel implements Comparable<Indel> {
	
	/** for indel type - Insertion*/
	public static final char INSERT = 'I';
	/** for indel type - Deletion*/
	public static final char DELETE = 'D';
	
	static final int BLANK_INT = -1;
	
	private final String chromosome;
	
	private final int indelStart;		
	private final int indelLength;
	/** In case of deletion the start and the end position of the deleted
	 * sequence in the reference is needed to be stored */
	private final int regionStart;		 
	/**
	 * in case of insertion only one position is only needed - 
	 * AF: but which position is used? the one to the left or the one to the right?
	 */
	private final int regionEnd; 		
	/** inserted sequence in case of insertion, deleted seq for deletions. */
	private final String indelSeq;		
	private final String manualComment;
	/** I for insertion, D for deletion */
	private final char indelType;		
	private final double quality;
	/** Set to true if this indel is part of a complex matched indel set, eg, insertion + deletion. */
	private final boolean matchFlag;
	private final int alignerId;
	/*Fields dropped in original design*/
	
	/** The total coverage at this location */
	private final int totalCov;
	/** the reference coverage at this location */
	private final int refCov;
	/** the number of reads suggesting this indel */
	private final int indelCov;
	private final int id;
	
	private int cancerCount;
	private int normalCount;
	private int zygosity;
	
	/**
	 * This function is an override for the Indel function which requires the
	 * match flag. If left off, this function assigns a value of false to the
	 * flag, and creates the Indel object.
	 * 
	 * @param chr
	 *            Chromosome object - should not contain "chr" as a prefix
	 * @param indelStart
	 *            The start location of the Indel. Assuming that it should be
	 *            the base to the left of an insertion, and it should be the
	 *            bases deleted, inclusive.
	 * @param indelLength
	 *            The number of bases inserted or deleted.
	 * @param regionStart
	 *            This should be the same as the IndelStart, if there is no
	 *            ambiguity.
	 * @param regionEnd
	 *            This should be the same as (indelStart + length -1) for
	 *            detions if there is no ambiguity, and should be (region start
	 *            +1) for insertions, if there's no ambiguity.
	 * @param indelSeq
	 *            The sequence of bases inserted or deleted
	 * @param manualComment
	 * @param totalCov
	 *            The total coverage at this location.
	 * @param refCov
	 *            The number of reads that support the reference allele
	 * @param indelCov
	 *            The number of reads that support the indel allele
	 * @param indelType
	 *            I for insertion, D for deletion
	 * @param quality
	 *            Quality Score
	 * @param zygosity
	 * 			  zygosity status
	 *            
	 */
	
	
	// ESCA-JAVA0138: ignore too many variables passed.
	public Indel(String chr, 
			int indelStart,
			int indelLength,
			int regionStart,
			int regionEnd,
			String indelSeq,
			String manualComment,
			int totalCov,
			int refCov,
			int indelCov,
			char indelType,
			double quality,
			int zygosity) {
		this(chr, indelStart, indelLength, regionStart, regionEnd, indelSeq,
				manualComment, totalCov, refCov, indelCov, indelType, quality,
				false, -1, -1, -1, -1, zygosity);
	}

	public Indel(String chr, 
			int indelStart,
			int indelLength,
			int regionStart,
			int regionEnd,
			String indelSeq,
			String manualComment,
			int totalCov,
			int refCov,
			int indelCov,
			char indelType,
			double quality,
			int id,
			int alignerId,
			int zygosity) {
		this(chr, indelStart, indelLength, regionStart, regionEnd, indelSeq,
				manualComment, totalCov, refCov, indelCov, indelType, quality,
				false, id, -1, -1, alignerId, zygosity);
	}

	/**
	 * Create the Indel object.
	 * 
	 * @param chr
	 *            Chromosome object - should not contain "chr" as a prefix
	 * @param indelStart
	 *            The start location of the Indel. Assuming that it should be
	 *            the base to the left of an insertion, and it should be the
	 *            bases deleted, inclusive.
	 * @param indelLength
	 *            The number of bases inserted or deleted.
	 * @param regionStart
	 *            This should be the same as the IndelStart, if there is no
	 *            ambiguity.
	 * @param regionEnd
	 *            This should be the same as (indelStart + length -1) for
	 *            detions if there is no ambiguity, and should be (region start
	 *            +1) for insertions, if there's no ambiguity.
	 * @param indelSeq
	 *            The sequence of bases inserted or deleted
	 * @param manualComment
	 * @param totalCov
	 *            The total coverage at this location.
	 * @param refCov
	 *            The number of reads that support the reference allele
	 * @param indelCov
	 *            The number of reads that support the indel allele
	 * @param indelType
	 *            I for insertion, D for deletion
	 * @param quality
	 *            Quality Score
	 * @param matchFlag
	 *            Set this to true if the indel will be matched to another indel
	 *            in the database (eg. insertions and deletions at the same
	 *            time.)
	 * @param id
	 *            A field for storing ids, when using Indel objects to represent
	 *            indels already inserted in the database
	 *            
	 * @param normalCount
	 * 			  The count of how many normals cell lines/tissues this snp was observed in
	 * @param cancerCount
	 *			  The count of how many cancer cell lines/tissues this snp was observed in 
	 * @param alignerId
	 * 			  The aligner id of the indel caller.
	 * 
	 * @param zygosity
	 * 			zygosity status
	 * 	 */
	// ESCA-JAVA0138: ignore too many variables passed.
	public Indel(String chr,
			int indelStart,
			int indelLength,
			int regionStart,
			int regionEnd,
			String indelSeq,
			String manualComment,
			int totalCov,
			int refCov,
			int indelCov,
			char indelType,
			double quality,
			boolean matchFlag,
			int id,
			int cancerCount,
			int normalCount,
			int alignerId,
			int zygosity) {
		this.chromosome = chr;
		this.indelStart = indelStart;
		this.indelLength = indelLength;
		this.regionStart = regionStart; // in case of deletion the start and the end position of the deleted
										// sequence in the reference is needed to be stored
		this.regionEnd = regionEnd;		// in case of insertion one position is only needed
		this.indelSeq = indelSeq; 		// inserted sequence in case of insertion
		this.indelType = indelType;
		this.quality = quality;
		this.manualComment = manualComment;
		this.totalCov = totalCov;
		this.refCov = refCov;
		this.indelCov = indelCov;
		this.matchFlag = matchFlag;
		this.id = id;
		this.cancerCount = cancerCount;
		this.normalCount = normalCount;
		this.alignerId = alignerId;
		this.zygosity = zygosity;
	}
	
	public final Indel copyIndel() {
		Indel B = new Indel(
				this.chromosome,
				this.indelStart,
				this.indelLength,
				this.regionStart, 
				this.regionEnd, 
				this.indelSeq.toUpperCase(), 
				this.manualComment,
				this.totalCov,
				this.refCov,
				this.indelCov,
				this.indelType, 
				this.quality,
				this.matchFlag,
				this.id,
				this.cancerCount,
				this.normalCount,
				this.alignerId,
				this.zygosity
				);
		return B;
	}

	
	
	/**
	 * get id - accessor function;
	 * @return 
	 */
	
	public final int getIndelStart() {
		return this.indelStart;
	}
	
	/**
	 * get chromosome - accessor function;
	 * @return 
	 */

	public final String getChromosome(){
		return this.chromosome;
	}

	/**
	 * get start postion- accessor function;
	 * @return 
	 */

	public final int getIndelLength(){
		return this.indelLength;
	}
	
	public final boolean getMatchFlag(){
		return this.matchFlag;
	}

	/**
	 * get start postion- accessor function;
	 * @return 
	 */

	public final int getRegionStart(){
		return this.regionStart;
	}
	
	/**
	 * get end position- accessor function;
	 * @return 
	 */
	public final int getRegionEnd(){
		return this.regionEnd;
	} 
	
	/**
	 * get indel sequence- accessor function;
	 * @return 
	 */
	public final String getIndelSeq(){
		return this.indelSeq;
	} 
	
	/**
	 * get aligner id- accessor function;
	 * @return 
	 */	

	public final double getQuality(){
		return this.quality;
	} 

	/**
	 * get manual comment - accessor function;
	 * @return 
	 */
	public final String getManualComment(){
		return this.manualComment;
	}
	
	/**
	 * get indel type - accessor function;
	 * @return 
	 */
	public final char getIndelType(){
		return this.indelType;
	}
	
	/**
	 * get indel type - id;
	 * @return 
	 */
	public final int getID(){
		return this.id;
	} 

	/**
	 * get alignerId - accessor function;
	 * @return 
	 */
	public final int getAlignerId(){
		return this.alignerId;
	} 

	/**
	 * get zygosity - accessor function;
	 * @return 
	 */
	public final int getZygosity(){
		return this.zygosity;
	} 

	/**
	 * CompareTo function compares the objects.
	 * @return 
	 */
	 // ESCA-JAVA0049:
	public final int compareTo(Indel a) {
		int y = this.indelType - a.indelType;
		if (y == 0) {
			final int t = this.chromosome.compareTo(a.chromosome);
			if (t == 0) {
				int u = this.regionStart - a.regionStart;			
				if (u == 0) {
					int v = this.regionEnd - a.regionEnd;			
					if (v == 0) {
						int w = this.indelStart - a.indelStart;			
						if (w == 0) {
							int x = this.indelLength - a.indelLength;
							if (x == 0) {
								if (this.indelSeq == null && a.indelSeq == null) {
									return 0;
								} else if (this.indelSeq == null ) {
									return -1;
								} else if (a.indelSeq == null) {
									return 1;
								} else { 
									return this.indelSeq.compareTo(a.indelSeq);
								}
							} else {
								return x;
							}
						}
						return w;
					} else {
						return v;
					}	
				} else{
					return u;
				}
			} else {
				return t;
			} 
		} else {
			return y;
		}
	}		

	public final int getTotalCov(){
		return this.totalCov;
	}
	
	public final int getRefCov(){
		return this.refCov;
	}
	
	public final int getIndelCov(){
		return this.indelCov;
	}
	
	public final int getCancerCount(){
		return this.cancerCount;
	}
	
	public final int getNormalCount(){
		return this.normalCount;
	}

	public final void setCancerCount(int i){
		this.cancerCount = i;
	}
	
	public final void setNormalCount(int i){
		this.normalCount = i;
	}
	
	
	
	/**
	 * get chromosome - accessor function;
	 * DO NOT USE THIS AS A REPLACEMENT FOR COMPARES!
	 * 
	 * @return 
	 * 
	 */
	public final String toString() {
		/* if you update this function, update headers() to match */
		String type = this.indelType==DELETE ? "del" : "ins";
		String zyg = (this.zygosity == 1 ? "heterozygous" : 
			(this.zygosity == 0 ? "homozygous" : (this.zygosity == 2 ? "hemizygous":"uncalled")));
		
		return this.id + "\t" + type + "\t" + this.chromosome + "\t" + this.indelStart
				+ "\t" + this.regionStart + "\t" + this.regionEnd 
				+ "\t" + this.indelLength + "\t" + this.indelCov + "\t" + this.refCov
				+ "\t" + this.indelSeq + "\t" + this.quality 
				+ "\t" + this.cancerCount + "\t" + this.normalCount  
				+ "\t" + zyg 
				+ "\t" + this.manualComment;
	}
	
	/**
	 * Function to print out headers to match the toString() function.
	 * @return
	 */
	public static final String header() {
		return "IndelID\tType\tChr\tStart\tReg.St.\tReg.End.\tLength\tindel.obs.\tref.obs.\tSeq\tQuality\tCancers" +
				"\tNormals\tzygosity\tcomment";
	}
	
}