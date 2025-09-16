package src.projects.AnnotationDatabase.objects;


/**
 * Record for an annotated region.
 * @author alirezak
 * @version 1.0
 * @param genome
 */

public class AnnotationRecord {
	private String chromosome;
	private int start;
	private int end;
	private String annotationName;
	private String annotationDescription;
	//private String sourceName;
	//private String sourceDetail;

	public AnnotationRecord (String chromosome, int start, int end, String annotationName, 
						String annotationDescription/*, String sourceName, String sourceDetail*/) {
		
		this.chromosome = chromosome;
		this.start = start;
		this.end = end;
		this.annotationName = annotationName;
		this.annotationDescription = annotationDescription;
		//this.sourceName = sourceName;
		//this.sourceDetail = sourceDetail; 
		
	}
	
	public String getChromosome (){
		return chromosome;
	};
	public int getStart(){
		return start;
	};
	public int getEnd(){
		return end;
	};
	public String getAnnotationName(){
		return annotationName;
	};
	public String getAnnotationDescription(){
		return annotationDescription;
	};
	/*
	public String getSourceName(){
		return sourceName;
	};
	public String getSourceDetail(){
		return sourceDetail;
	};
	*/
	public void setAnnotationName(String a){
		annotationName = a;  
	};
	public void setAnnotationDescription(String a){
		annotationDescription = a;
	};
	/*
	public void setSourceName(String a){
		sourceName = a;
	};
	public void setSourceDetail(String a){
		sourceDetail= a;
	};
	*/
	
	public String toString() {
		String anName = annotationName;
		String anDes = annotationDescription;
		if (annotationName == null || annotationName.length() == 0) {
			anName = "NA";
		}
		if (annotationDescription== null || annotationDescription.length() == 0) {
			anDes = "NA";
		}

		return 
		this.chromosome + "\t" + 
		this.start + "\t" + 
		this.end + "\t" + 
		anName + "\t" + 
		anDes; 

	}
}
