package src.projects.MutationAnalysis.objects;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class AnnotationSummary {
	private int id;
	private String chr;
	private int start;
	private int end;	
	private String name;
	private String displayId;

	
	public AnnotationSummary (int id, String chr, int start, int end, String name, String displayId) {
		this.name = name;
		this.displayId = displayId;
		this.id = id;
		this.chr = chr;
		this.start = start;
		this.end = end;
	}
	
	public String getName () {
		return name;
	}

	public String getDisplayId () {
		return displayId;
	}

	public String getChr() {
		return chr;
	}

	public int getId() {
		return id;
	}

	public int getStart() {
		return start;
	}
	public int getEnd() {
		return end;
	}

	public String toString () {
		return id + ":" + chr +"|" + start + "|" + end + ":" + name + ":" + displayId; 
	}
	
	public static String header() {
		return "annotation_id:chromosome|start|end:annotation_type:display_id";
	}
	
}
