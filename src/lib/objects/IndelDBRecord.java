package src.lib.objects;

import java.util.ArrayList;

/**
 * Indel DB Record - Documentation not provided by original author.
 * @author alireza (??)
 * @version $Revision$
 */
public class IndelDBRecord {
	private IndelCoordinates indelInfo;
	private int cancerCount;
	private int normalCount;
	private ArrayList<String> dbsnpIds;
	public IndelCoordinates getIndel() {
		return indelInfo;
	}
	
	public ArrayList<String> getDbsnpIds(){  
		return dbsnpIds;
	}
	public IndelDBRecord(IndelCoordinates i, int cancer, int normal, ArrayList<String> ids) {
		indelInfo = i;
		cancerCount = cancer;
		normalCount = normal;
		dbsnpIds = ids;
		
	}

	public static String header() {
		return IndelCoordinates.header() + "\tcancer_count\tnormal_count\tdbsnp_ids";
	}
	
	public String toString() {
		if (dbsnpIds == null || dbsnpIds.size() == 0 ) {
			return indelInfo.toString() + "\t" + cancerCount + "\t" + normalCount + "\tna"; 
		}
		String ids = dbsnpIds.get(0);
		for (int i=1; i<dbsnpIds.size(); i++) {
			ids += "," + dbsnpIds.get(i);
		}
		return indelInfo.toString() + "\t" + cancerCount + "\t" + normalCount + "\t" + ids;
	}

	public int getCancerCount() {
		return cancerCount;
	}
	
	public int getNormalCount() {
		return normalCount;
	}
}

