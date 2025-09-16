package src.projects.MutationAnalysis.objects;

import src.projects.VariationDatabase.objects.SNP_TYPE;

/**
 * 
 * @author alirezak
 * @version 1.0
 * 
 */

public class AnnotatedVariation implements Comparable<AnnotatedVariation>{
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
	private SNP_TYPE synTag;
	VHDBAnnotationRecrod VHDB_annotationRecord;
	
	public AnnotatedVariation(char type, String chr, int id, int start, int end, 
							String obs, String ref, SNP_TYPE synTag, VHDBAnnotationRecrod VHDB_annotationRecord) {
		this.type = type; 
		this.chr = chr;
		this.id = id;
		this.start = start;
		this.end = end;
		this.obs = obs;
		this.ref = ref;
		this.synTag = synTag;
		this.VHDB_annotationRecord = VHDB_annotationRecord;
	}
	
	public char getType() {return type;}
	public  String getChr() {return chr;}
	public  int getId() {return id;}
	public  int getStart() {return start;}
	public  int getEnd() {return end;}
	public String getObs (){return obs;}
	public String getRef (){return ref;}
	public SNP_TYPE getSynTage() {return synTag;}
	public VHDBAnnotationRecrod getVHDB_annotationRecord(){
		return VHDB_annotationRecord;
	}
	

	@Override
	public int compareTo(AnnotatedVariation o) {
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
		String stag = "";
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
			stag = "na";
		}

		return this.type + "\t" +  
		this.chr + "\t" +
		this.id + "\t" +
		this.start + "\t" +
		this.end + "\t" +
		this.obs + "\t" +
		this.ref + "\t" +
		stag + "\t" +
		this.VHDB_annotationRecord.toStringInLine();
	}

	public static String header() {
		return "type\t" +  
		"chr\t" +
		"id\t" +
		"start\t" +
		"end\t" +
		"obs\t" +
		"ref\t" +
		"synonymous\t"+
		VHDBAnnotationRecrod.header();
	}
}

