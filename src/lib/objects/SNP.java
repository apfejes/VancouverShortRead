package src.lib.objects;

import src.projects.VariationDatabase.objects.SNPRecord;

// ESCA-JAVA0136: ignore too many methods warning.
// ESCA-JAVA0100:
/**
 * @version $Revision: 3553 $
 * @author 
 */
public class SNP implements Comparable<SNP> {
	
	static final int BLANK_INT = -1;
	
	
	String chr = null;
	int position = BLANK_INT;
	char alternative = ' ';
	int coverage_snp = BLANK_INT;
	int coverage_ref = BLANK_INT;
	int coverage_total = BLANK_INT;
	int misc = BLANK_INT;
	char cannonical = ' ';
	double quality = 0d;
	/** Hetrozygous -1 is uncalled, 0 is homozygous, 1 is heterozygous; */
	int hetrozygous = -1;
	//String id = null;
	int id = -1;
	int cancer_count = 0;
	int normal_count = 0;
	int aligner_id = -1;
	
		
		
	// ESCA-JAVA0138:
	/**
	 * @param chr
	 * @param pos
	 * @param alt
	 * @param cannon
	 * @param obs_snp
	 * @param obs_ref
	 * @param total
	 * @param misc
	 * @param quality
	 * @param hetrozygous		Hetrozygous: -1 is uncalled, 0 is false (homozygous), 1 is true (heterozygous); 
	 * @param id
	 * @param cancer_count
	 * @param normal_count
	 * @param aligner_id
	 * 
	 */
	public SNP(String chr, int pos, char alt, char cannon, int obs_snp, int obs_ref, int total,
			int misc, double quality, int hetrozygous, int id, int cancer_count, int normal_count, int aligner_id) {
		
		this.chr = chr;
		this.position = pos;
		this.alternative = alt;
		this.cannonical = cannon;
		this.coverage_snp = obs_snp;
		this.coverage_ref = obs_ref;
		this.coverage_total = total;
		this.misc = misc;
		this.quality = quality;
		this.hetrozygous = hetrozygous;
		this.id = id;	
		this.cancer_count = cancer_count;
		this.normal_count = normal_count;
		this.aligner_id = aligner_id;
		
	}
	
	public SNP copy_snp() {
		SNP B = new SNP(
						this.chr,
						this.position,
						this.alternative,
						this.cannonical,
						this.coverage_snp,
						this.coverage_ref,
						this.coverage_total, 
						this.misc,
						this.quality,
						this.hetrozygous,
						this.id,
						this.cancer_count,
						this.normal_count,
						this.aligner_id);
		return B;
	}
	
	public void set_cancer_count (int c) {
		cancer_count = c;
	}
	
	public void set_normal_count (int c) {
		normal_count = c;
	}

	public void set_position(int A) {
		this.position = A;
	}
	
	public int get_id() {
		return this.id;
	}
	
	
	public int compareTo(SNP o) {
		int c = this.chr.compareTo(o.chr);
		if (c != 0){
			return c;
		}
		return this.position - o.position;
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
	
	public final int get_hetrozygous() {
		return this.hetrozygous;
	}
	
	
	/**
	 * get misc value - accessor function;
	 * @return
	 */
	public final int get_misc_value() {
		return this.misc;
	}
	
	/**
	 * get quality value - accessor function;
	 * @return
	 */
	public final double get_quality() {
		return this.quality;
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
	public final int get_total_coverage() {
		return this.coverage_total;
	}

	/**
	 * get count - accessor function;
	 * @return
	 */
	 public final int get_coverage_snp() {
		return this.coverage_snp;
	}
	
	/**
	 * get count - accessor function;
	 * @return
	 */
	public final int get_coverage_ref() {
		return this.coverage_ref;
	}
	 
	/**
	 * subtract Y from current position
	 * @param Y
	 */
	public final void addto_position(int Y) {
		this.position += Y;
	}
	
	/**
	 * set value of snp.misc property
	 * @param Y
	 */
	public final void set_misc_value(int Y) {
		this.misc = Y;
	}

	/**
	 * set value of aligner_id property
	 * @param Y
	 */
	public final void set_aligner_id(int Y) {
		this.aligner_id = Y;
	}
	
	/**
	 * get aligner_id - accessor function;
	 * @return
	 */
	public final int get_aligner_id() {
		return this.aligner_id;
	}
	 
	
	
	/**
	 * if you modify this modify the header accordingly
	 * @return String representation of the SNP object.
	 */
	public final String toString() {
		return this.id + "\t" + this.chr + "\t" + this.position + "\t" + 
		this.alternative + "\t" + this.cannonical + "\t" + 
		this.coverage_snp + "\t" + this.coverage_ref + "\t" +
		this.cancer_count + "\t" + this.normal_count;
	}
	
	/**
	 * header
	 * @return
	 */
	public static final String header(){
		return "id" + "\t" + "chr" + "\t" + "position" + "\t" + 
		"alternative" + "\t" + "cannonical" + "\t" + 
		"coverage_snp" + "\t" + "coverage_ref" + "\t" +
		"cancer_count" + "\t" + "normal_count";
		
	}
	
	/**
	 * Warning - this function is also being used by PSQL_SNP_Insert - do not
	 * change the order without changing the corresponding fields elsewhere.
	 * @return String representation of the SNP object.
	 */
	public final String toKey() {
		return this.chr + "\t" + this.position + "\t" + 
		this.alternative + "\t" + this.cannonical;
	}
	
	
	public final SNPRecord toSNPRecord() {
		return new SNPRecord(this.chr, this.position, this.alternative, this.cannonical, this.id);
	}
	

	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int get_cancer_count() {
		return this.cancer_count;
	}

	/**
	 * get position - accessor function;
	 * @return
	 */
	public final int get_normal_count() {
		return this.normal_count;
	}
	
	public void set_snp_obs(Integer v) {
		this.coverage_snp = v;
		
	}

	public void set_canonical_obs(Integer v) {
		this.coverage_ref = v;
	}

	public void set_id(int id) {
		this.id = id;
	}

}