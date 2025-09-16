package src.projects.VariationDatabase.objects;
/**
 * 
 * @author alirezak
 * @version 1.0
 * 
 */
public class LibraryInfo{

	private String name; //eg. HSxxx
	private String protocol; //eg. Genome
	private String sampleInfo; //eg. Lymphoma_DLBCL_lymph-node
	private boolean cancer;
	
	public LibraryInfo(String name, String protocol, String sampleInfo, boolean cancer){
		this.name = name;
		this.protocol = protocol;
		this.sampleInfo = sampleInfo;
		this.cancer = cancer;
	}
	
	public String getName(){
		return name;
	}
	public String getProtocol(){
		return protocol;
	}

	public String getSampleInfo(){
		return sampleInfo;
	}

	public boolean getCancer(){
		return cancer;
	}

	public String toString(){
		if (cancer){
			return name + "_" + protocol + "_" + sampleInfo + "_cancer";
		}
		return name + "_" + protocol + "_" + sampleInfo + "_control";
	}
}
