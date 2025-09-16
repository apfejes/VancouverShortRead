package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;

import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class VariationAnnotationRecord implements Comparable<VariationAnnotationRecord>{
	
	private VariationRecord variation;
	private ArrayList <AnnotationSummary> annotations;
	
	public VariationAnnotationRecord(VariationRecord vr, ArrayList <AnnotationSummary> ar) {
		this.variation = vr; 
		// ESCA-JAVA0256:
		this.annotations = ar;
	}

	public VariationRecord getVariation() {
		return variation;
	}
	
	public ArrayList <AnnotationSummary> getAnnotations() {
		// ESCA-JAVA0259:
		return annotations;
	}
	
	@Override
	public int compareTo(VariationAnnotationRecord o) {
		return this.variation.compareTo(o.variation);
	}

	public String annotString(){
		
		String s = "";
		
		if (annotations != null && annotations.size() != 0) {
			for (AnnotationSummary a:annotations) {
				if (s.length() == 0){
					s = a.toString();
				} else {
					s += "\t" + a;
				}
			}
		}
		
		return s; 
	}

	public String toString(){
		
		String s = "";
		
		if (annotations != null && annotations.size() != 0) {
			for (AnnotationSummary a:annotations) {
				if (s.length() == 0){
					s = a.toString();
				} else {
					s += "\t" + a;
				}
			}
		}
		
		return variation.toString() + s; 
	}

	public static String header() {
		return VariationRecord.header() + "\t" + AnnotationSummary.header();
	}
}

