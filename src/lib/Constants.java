package src.lib;

/**
 * Constants used in the Vancouver Short Read Analysis Package
 * 
 * @version $Revision: 3114 $
 * @author
 */
public class Constants {
	
	/** fixed value of 10, for modulus */	public static final int		MOD_TEN 				= 10;
	/** fixed value of 100, for modulus */	public static final int		MOD_ONE_HUNDRED 		= 100;
	/** fixed value of 1000, for modulus */	public static final int		MOD_HUNDRED_THOUSAND 	= 100000;
	
	/** Mostly Deprecated value for working with old Illumina data sets */
	public static final int 	ILLUMINA_BASE_MAX_32 	= 32;
	
	/** fixed value of 100, definition of percentage */
	public static final int		PERCENT_100 			= 100;
	
	/** Colours On = 255 */
	public static final int		COLOURS_ON 				= 255;
	/** Colours half = 126 */
	public static final int		COLOURS_HALF 			= 126;
	/** Colours half = 0 */
	public static final int		COLOURS_OFF				= 0;
	
	/** values used in Transcript Bias */
	public static final int   BIAS_PERCENT 			= 100;
	/** values used in Transcript Bias */
	public static final int   BIAS_MARGIN 			= 20;
	/** values used in Transcript Bias */
	public static final float BIAS_MARGIN_F 		= 20f;
	
	/** Protein Sequence Specific - size of protein to print out on either side of mutation identified*/
	public static final int PRINT_FLANK_SIZE = 25;
	
	private Constants() {}
				
	/** File Type - snp */			public static final String FILE_TYPE_SNP = "snp";
	/** File Type - eland */		public static final String FILE_TYPE_ELAND = "eland";
	/** File Type - bed */			public static final String FILE_TYPE_BED = "bed";
	/** File Type - gff */			public static final String FILE_TYPE_GFF = "gff";
	/** File Type - maq */			public static final String FILE_TYPE_MAQ = "maq";
	/** File Type - eland ext*/		public static final String FILE_TYPE_ELANDII = "elandext";
	/** File Type - mapview */		public static final String FILE_TYPE_MAPVIEW = "mapview";
	/** File Type - vulgar */		public static final String FILE_TYPE_VULGAR = "vulgar";
	/** File Type - bowtie */		public static final String FILE_TYPE_BOWTIE = "bowtie";
	/** File Type - sam */			public static final String FILE_TYPE_SAM = "sam";
	/** File Type - bam */			public static final String FILE_TYPE_BAM = "bam";
	/** File Type - sam-split */	public static final String FILE_TYPE_SAM_SPLIT = "sam-split";
	/** File Type - sam-filter */	public static final String FILE_TYPE_SAM_FILTER = "sam-filter";
	/** File Type - wig */			public static final String FILE_TYPE_WIG = "wig";
	/** File Type - interval */		public static final String FILE_TYPE_INTERVAL = "interval";
	/** File Type - A specific keyword to ignore deletions in sam file types.*/
	public static final String FILE_TYPE_SAM_IGNORE_DELETION="sam-ignore-deletion"; 	
	/** Maximum size for a buffer when using mark() */
	public static final int MARK_BUFFER_SIZE = 200000000;
	
	
}
