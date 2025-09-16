package src.projects.MutationAnalysis.objects;

/**
 * Set of constants used by other APIs
 * @author alirezak
 * @version 1.0
 */
public class Constants {

	private Constants(){}
	
	public static final double GENOME_LENGTH = 3e9;
	public static final int NUM_SUMATIC_SNVS = 1000; //average number of somatic mutations in a cancer genome.
	public  static final int ACEVIEW_COLUMNS = 2;
	public  static final int BIOMART_COLUMNS = BioMartAnnotRecord.NUM_ATTRIBUTES;
	public static final String SUMMARY_FILE_EXTENTION = ".summary";
	public  static final String VARIATION_FILE_EXTENTION = ".var";
	public  static final String HTML_FILE_EXTENTION = ".html";
	public static final String COMPLETED_FILE_EXTENTION = ".completed";
}
