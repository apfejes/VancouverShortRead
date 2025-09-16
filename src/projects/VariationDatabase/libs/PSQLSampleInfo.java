package src.projects.VariationDatabase.libs;

import java.sql.ResultSet;
import java.util.HashMap;

import src.lib.ioInterfaces.Log_Buffer;


/**
 * 
 * @author afejes
 * @version 0.0
 */
public class PSQLSampleInfo{

	
	private static HashMap<Integer, String> SampleInfo = null;
	private static Log_Buffer LB = null;
	private static PSQLutils psqlu = null;
	private static boolean sampleDB = false;

	
	/**
	 * Use this interface for an external DB.
	 * @param logbuffer
	 * @param const_file
	 */
	public PSQLSampleInfo(Log_Buffer logbuffer, String const_file) {
		LB = logbuffer;	
		LB.Version("PSQL Sample Information DB Handler - external db", "$Revision: 3509 $");
		sampleDB = true;
		psqlu = new PSQLutils(LB, const_file, "SampleDB");
		createSampleInfo();
	}
	
	public PSQLSampleInfo(Log_Buffer logbuffer, PSQLutils pu) {
		LB = logbuffer;	
		LB.Version("PSQL Sample Information DB Handler - internal db", "$Revision: 3509 $");
		sampleDB = false;
		psqlu = pu;
		createSampleInfo();
	}
	
	
	
	public void close() {
		if (SampleInfo != null) {
			SampleInfo.clear();
			SampleInfo = null;
		}
		if (sampleDB) {
			psqlu.close();
			psqlu = null;
		}
	}
	
	public String get(int sample_id) {
		return (SampleInfo.containsKey(sample_id) ? SampleInfo.get(sample_id) : "no_library_information");
	}


	public static void createSampleInfo() {
		
		if (!sampleDB) { //uses PSQL interface for the standard vdb.
			String q = "select sample_id, tissue, type, pathology_alias, anatomic_site, " +
				"cell_line_name, original_source_description from sample"; 
			ResultSet libs = psqlu.select_statement(q);
			SampleInfo = new HashMap<Integer, String>();
			while (PSQLutils.do_next(libs)) {
				String t = PSQLutils.get_field_String(libs, "tissue");
				String ty = PSQLutils.get_field_String(libs, "type");
				String pa = PSQLutils.get_field_String(libs, "pathology_alias"); 
				String as = PSQLutils.get_field_String(libs, "anatomic_site");
				String cl = PSQLutils.get_field_String(libs, "cell_line_name");
				String os = PSQLutils.get_field_String(libs, "original_source_description"); 
				
				//clean up data - pathology alias is notoriously bad, and type is frequently missing.
				if (pa != null && pa.startsWith("Tumor")) {
					pa = pa.replace("Tumor (", "");
					pa = pa.replace(")", "");
					pa = pa.trim();
				}
				StringBuffer data = new StringBuffer();			
				data.append((t == null || t.isEmpty()) ? "" : t);
				data.append((ty == null || ty.isEmpty()) ? "" : ((data.length() != 0) ? "\t" : "") + ty );
				data.append((pa == null || pa.isEmpty()) ? "" : ((data.length() != 0) ? "\t" : "") + pa );
				data.append((as == null || as.isEmpty()) ? "" : ((data.length() != 0) ? "\t" : "") + as );
				data.append((cl == null || cl.isEmpty()) ? "" : ((data.length() != 0) ? "\t" : "") + cl );
				data.append((os == null || os.isEmpty()) ? "" : ((data.length() != 0) ? "\t" : "") + os );
				SampleInfo.put(PSQLutils.get_field_Integer(libs, "sample_id"), data.toString());
			}
			PSQLutils.close_resultset(libs);
		} else {	//use psqlu for external sampledb.
			//TODO: Fill in code here.
		}
	}

	
	
}

