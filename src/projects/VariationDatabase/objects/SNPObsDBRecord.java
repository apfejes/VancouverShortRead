package src.projects.VariationDatabase.objects;

import java.util.ArrayList;

/**
 * 
 * @author alirezak
 * @version 1.0
 */
public class SNPObsDBRecord {
	private SNPObsRecord SNPInfo;
	private ArrayList<String> dbsnpIds;
	public SNPObsRecord getSNP() {
		return SNPInfo;
	}
	
	public ArrayList<String> getDbsnpIds(){  
		// ESCA-JAVA0259:
		return dbsnpIds;
	}
	public SNPObsDBRecord (SNPObsRecord si, ArrayList<String> ids) {
		SNPInfo = si;
		// ESCA-JAVA0256:
		dbsnpIds = ids;
	}

	public static String header() {
		return "id\tchr\tposition\talternative\tcannonical\tcoverage_snp\tcoverage_ref\tcancer_count\tnormal_count\tdbsnp_ids";
	}
	
	public String toString() {
		if (dbsnpIds == null || dbsnpIds.size() == 0 ) {
			return SNPInfo + "\tna"; 
		}
		String ids = dbsnpIds.get(0);
		for (int i=1; i<dbsnpIds.size(); i++) {
			ids += "," + dbsnpIds.get(i);
		}
		return SNPInfo + "\t" + ids;
	}
	public String getSummary() {
		return SNPInfo.getChromosome() + "\t" + SNPInfo.getPosition();
	}
	
}

