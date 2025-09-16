package src.projects.MutationAnalysis.objects;

import java.util.ArrayList;
import java.util.HashSet;

import src.projects.VariationDatabase.objects.LibraryInfo;

/**
 * 
 * @author alirezak
 * @version 1.0
 */
public class VHDBAnnotationRecrod {
	private ArrayList <LibraryInfo> cancerLibs; //cancer libraries containing the variation
	private ArrayList <LibraryInfo> controlLibs; //control libraries containing the variation
	private HashSet <String> annotations; //eg. dbsnp130:rs398090,rna_edit:830980,...
	
	public VHDBAnnotationRecrod(ArrayList <LibraryInfo> cancerLibs, ArrayList <LibraryInfo> controlLibs,
			HashSet <String> annotations){ 
		// ESCA-JAVA0256:
		this.cancerLibs = cancerLibs; //cancer libraries containing the variation
		// ESCA-JAVA0256:
		this.controlLibs = controlLibs; //control libraries containing the variation
		// ESCA-JAVA0256:
		this.annotations= annotations; //eg. dbsnp130:rs398090,rnaedit:830980,...	
	}
	
	public ArrayList <LibraryInfo> getCancerLibs(){ 
		// ESCA-JAVA0259:
		return cancerLibs;
	}
	public ArrayList <LibraryInfo> getControlLibs(){ 
		// ESCA-JAVA0259:
		return controlLibs;
	}
	public HashSet <String> getAnnotations(){ 
		// ESCA-JAVA0259:
		return annotations;
	} 
	
	public String toString(){
		String res = "\tcancer libs:";
		for (LibraryInfo lr:cancerLibs){
			res += lr.toString() + "\t";
		}
		res += "\n\tcontrol libs:";
		for (LibraryInfo lr:controlLibs){
			res += lr.toString() + "\t";
		}
		res += "\n\tannotation_sets:";
		for (String a:annotations){
			res += a + "\t";
		}

		return res;
	}

	public String toStringInLine(){
		String res = cancerLibs.size() + "\t" + controlLibs.size() + "\t";
		for (LibraryInfo lr:cancerLibs){
			res += lr.getName()+ ",";
		}
		res += "\t";
		for (LibraryInfo lr:controlLibs){
			res += lr.getName()+ ",";
		}
		res += "\t";
		for (String a:annotations){
			res += a + ",";
		}

		return res;
	}

	public static String header() {
		return "cancer_count\tnormal_count\tcancer_libs\tnormal_libs\tannotations";
	}
} 
