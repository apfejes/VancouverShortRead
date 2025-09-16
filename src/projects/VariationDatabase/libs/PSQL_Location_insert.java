package src.projects.VariationDatabase.libs;

import java.util.ArrayList;
import java.util.UUID;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.objects.Location;


/**
 * Class for insertion of location objects into the Variation Database
 * @author VSRAP
 * @version $Revision: 3458 $
 */
public class PSQL_Location_insert {

	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLroutines pr = null;
	
	public PSQL_Location_insert(Log_Buffer logbuffer, String psql_file, String db_name) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("PSQL_Location_insert", "$Revision: 3458 $");
			display_version = false;
		}
		pr = new PSQLroutines(LB, psql_file, db_name);	
	}

	
	public void close() {
		pr.close();
	}
	
	
	
	/* pass through query */
	public int get_annotation_xlat_id(String annotation_name) { return pr.get_annotation_xlat_id(annotation_name); }
	public int vacuum(String table) { return pr.run_SQL("vacuum " + table); }	
	public int update_annotation_desc(int xlat_id, String desc) { return pr.update_annotation_desc(xlat_id, desc); }
	
	
	/**
	 * 
	 * @param locs
	 * @param xlat_id
	 */
	// ESCA-JAVA0138:
	public void insert_Locations(ArrayList<Location> locs, int xlat_id) {

		int snp_ins = 0;
		int obs_ins = 0;

		LB.notice(locs.size() + " locations to process");
		
		LB.notice("Create temporary table with all locations.");
		String uuid = UUID.randomUUID().toString();				//Generate random session id to be used as a random table name
		uuid = uuid.replace("-", "");
		String table_name = "tbl_" + uuid;
		pr.delete_if_exists(table_name);
		
		
		int temp_rows = pr.create_and_import_locations(locs, table_name);
				
		LB.notice("Pushed " + temp_rows + " rows into temporary storage");
		
		LB.notice("indexing table...");
		String idx_tmp = "create index " + table_name + "_cp on " + table_name + " (chromosome,position)";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_cpco on " + table_name + " (chromosome,position,canonical,observed)";
		pr.run_SQL(idx_tmp);
	
		LB.notice("Set Begin work...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);
		
		LB.notice("Lock table snp exclusive...");
		w = "LOCK TABLE snplock";
		pr.run_SQL(w);
		
		LB.notice("looking for new snp entries...");
		
		String s2 = "INSERT INTO snp (chromosome, position, canonical, observed) (" +
				"SELECT DISTINCT a.chromosome, a.position, a.canonical, a.observed FROM " + table_name + " as a " +
				"LEFT JOIN snp as b on (a.chromosome = b.chromosome AND a.position = b.position " +
				"AND a.canonical = b.canonical AND a.observed = b.observed ) " +
				"WHERE b.snp_id is null)";
		snp_ins = pr.run_SQL(s2);	
		LB.notice("total new snp rows inserted :     " + snp_ins);
	
		LB.notice("End (commit) work...");
		w = "COMMIT WORK";
		pr.run_SQL(w);
		
		LB.notice("Set Begin work...");
		w = "BEGIN WORK";
		pr.run_SQL(w);
		
		
		/*LB.notice("analyze");
		w = "analyze " + table_name;
		pr.run_SQL(w);*/
		
		LB.notice("Create Index on " + table_name);
		w = "Create index temp_" + table_name + " on " + table_name +
				" (chromosome, position, canonical, observed)";
		pr.run_SQL(w);
		
		
		LB.notice("Lock table annotation exclusive...");
		w = "LOCK TABLE annotation";
		pr.run_SQL(w);
		
		LB.notice ("inserting new annotations...");	
		String s3 = "INSERT INTO annotation (snp_id, xlat_id, notes ) " +
				"(SELECT a.snp_id, '" + xlat_id + "', b.notes " +
				"FROM " + table_name + " as b , snp as a "+
				"LEFT JOIN annotation as c on (a.snp_id = c.snp_id and c.xlat_id = '" + xlat_id + "') " +
				"WHERE a.chromosome = b.chromosome " +
				"AND a.position = b.position AND a.canonical = b.canonical AND a.observed = b.observed " +
				"and c.snp_id is null )";
		obs_ins = pr.run_SQL(s3);
		LB.notice("total new observations inserted : " + obs_ins);
		
		LB.notice("End (commit) work...");
		w = "COMMIT WORK";
		pr.run_SQL(w);
		
		LB.notice("dropping temporary table...");
		String s4 = "DROP TABLE " + table_name;
		pr.run_SQL(s4);
	}

	

	
	
}
