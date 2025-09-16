package src.projects.VariationDatabase.objects;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class VariationRecord implements Comparable<VariationRecord>{
	public static final char INDEL_CLASS_DELETION = 'D';
	public static final char INDEL_CLASS_INSERTION = 'I';
	public static final char SNP_CLASS = 'S';

	private char type;
	private String chr;
	private int id;
	private int start;
	private int end;
	private String obs;
	private String ref;
	private String libraryIds;
	private SNP_TYPE synTag;
	private int cancerCount;
	private int normalCount;
	private String comments;

	public VariationRecord(char type, String chr, int id, int start, int end, 
			String obs, String ref, String libraryIds, SNP_TYPE synTag, int cancerCount, int normalCount, String comments) {
		this.type = type; 
		this.libraryIds = libraryIds;
		this.chr = chr;
		this.id = id;
		this.start = start;
		this.end = end;
		this.obs = obs;
		this.ref = ref;
		this.synTag = synTag;
		this.cancerCount = cancerCount;
		this.normalCount = normalCount;
		this.comments = comments;

	}

	public char getType() {return type;}
	public  String getLibraryIds() {return libraryIds;}
	public  String getChr() {return chr;}
	public  int getId() {return id;}
	public  int getStart() {return start;}
	public  int getEnd() {return end;}
	public String getObs (){return obs;}
	public String getRef (){return ref;}
	public SNP_TYPE getSynTage() {return synTag;}
	public  int getCancerCount() {return cancerCount;}
	public  int getNormalCount() {return normalCount;}
	public String getComments() {return comments;}

	@Override
	public int compareTo(VariationRecord o) {
		int c = this.chr.compareTo(o.chr);
		if (c != 0) {
			return c;
		}
		if (this.start != o.start) {
			return this.start - o.start;
		}
		if (this.end != o.end) {
			return this.end - o.end;
		}
		return 0;
	}

	public String toString(){
		String stag = "unknown";
		if (synTag == SNP_TYPE.NON_CODING){
			stag = "nc";
		}
		else if (synTag == SNP_TYPE.SYNOUNYMOUS){
			stag = "syn";
		}
		else if (synTag == SNP_TYPE.NON_SYNOUNYMOUS){
			stag = "nsyn";
		}
		else if (synTag == SNP_TYPE.NON_SENSE){
			stag = "nsen";
		} else {
			stag = "unknown";
		}

		String com = "";
		if (comments != null){
			com = comments;
		}
		return this.type + "\t" +  
		this.chr + "\t" +
		this.id + "\t" +
		this.start + "\t" +
		this.end + "\t" +
		this.obs + "\t" +
		this.ref + "\t" +
		stag + "\t" +
		cancerCount + "\t" +
		normalCount + "\t" +
		this.libraryIds + "\t" + com;
	}

	public String toKey(){

		return this.type + "\t" +  
		this.chr + "\t" +
		this.id + "\t" +
		this.start + "\t" +
		this.end + "\t" +
		this.obs + "\t" +
		this.ref;
	}

	/*
	public String basicKeys(){
		String stag = "unknown";
		if (synTag == SNP_TYPE.NON_CODING){
			stag = "nc";
		}
		else if (synTag == SNP_TYPE.SYNOUNYMOUS){
			stag = "syn";
		}
		else if (synTag == SNP_TYPE.NON_SYNOUNYMOUS){
			stag = "nsyn";
		}
		else if (synTag == SNP_TYPE.NON_SENSE){
			stag = "nsen";
		} else {
			stag = "unknown";
		}

		return this.type + "\t" +  
		this.chr + "\t" +
		this.id + "\t" +
		this.start + "\t" +
		this.end + "\t" +
		this.obs + "\t" +
		this.ref + "\t" +
		this.cancerCount + "\t" +
		this.normalCount + "\t" +
		this.getLibraryIds() + "\t" +
		this.getLibraryIds().split(",").length + "\t" + stag;


	}

	public static String basicKeysHeader(){

		return "type \t" +  
		"chromosome\t" +
		"id\t" +
		"start\t" +
		"end\t" +
		"variation_obs\t" +
		"reference_obs\t" +
		"all_cancer_samples_containg_mutation\t" +
		"all_normal_samples_containg_mutation\t" +
		"target_samples_with_mutation\t" +
		"target_samples_with_mutation_count\tvariation_type";
	}*/

	public static String header() {
		return "#type\t" +  
		"chr\t" +
		"id\t" +
		"start\t" +
		"end\t" +
		"variation allele\t" +
		"reference\t" +
		"variation_type\t"+
		"number of cancer samples with variation\t"+
		"number of normal samples with variation\t" +
		"samples with variation\t" + 
		"notes";
	}

	public static int getIndexType(){
		return 0;			
	}
	public static int getIndexChr(){
		return 1;
	}
	public static int getIndexId(){
		return 2;
	}
	public static int getIndexStart(){
		return 3;
	}
	public static int getIndexEnd(){
		return 4;
	}
	public static int getIndexVarObs(){
		return 5;
	}
	public static int getIndexRefObs(){
		return 6;
	}
	public static int getIndexVarType(){
		return 7;
	}
	public static int getIndexCancer(){
		return 8;
	}
	public static int getIndexNormal(){
		return 9;
	}
	public static int getIndexSamples(){
		return 10;
	} 
	public static int getIndexNotes(){
		return 11;
	}
	public static String basicHeader() {
		return "type\t" +  
		"chr\t" +
		"id\t" +
		"start\t" +
		"end\t" +
		"obs\t" +
		"ref\t" +
		"library_ids\tlibrary_count";
	}

	public static int getElementsCount() {
		return 12;
	}

}

