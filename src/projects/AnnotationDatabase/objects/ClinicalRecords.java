package src.projects.AnnotationDatabase.objects;

/**
 * A clinical data record.
 * @author alirezak
 * @version 1.0
 */

public class ClinicalRecords {
	private String libName;
	private int os;
	private int osCode;
	private int pfs;
	private int pfsCode;
	
	public ClinicalRecords (String lib, int os, int osCode, int pfs, int pfsCode){
		this.libName = lib;
		this.os = os;
		this.osCode = osCode;
		this.pfs = pfs;
		this.pfsCode = pfsCode;
	}
	
	public String getLibName(){
		return libName;
	}
	public int getOs(){
		return os;
	}
	public int getOsCode(){
		return osCode;
	}
	public int getPfs(){
		return pfs;
	}
	public int getPfsCode(){
		return pfsCode;
	}

}
