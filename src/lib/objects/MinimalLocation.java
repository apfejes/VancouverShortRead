package src.lib.objects;


/**
 * An Object for the minimal amount of information required in a location
 * @author VSRAP
 * @version $Revision: 3372 $
 */

public class MinimalLocation {

	private final String chr;
	private final int start;
	private final int end;
	private final char strand;
	private final String name;
	
	public MinimalLocation(String chromosome, int start, int end) {
		this.chr = chromosome;
		this.start = start;
		this.end = end;
		this.strand = '-';
		this.name = null;
	}
	
	public MinimalLocation(String chromosome, int start, int end, char strand, String name) {
		this.chr = chromosome;
		this.start = start;
		this.end = end;
		this.strand = strand;
		this.name = name;
	}
	
	public String get_chr()  { return this.chr; }
	public int get_start()  { return this.start; }
	public int get_end()  { return this.end; }
	public char get_strand() { return this.strand; }
	public String get_name() { return this.name; }
}
