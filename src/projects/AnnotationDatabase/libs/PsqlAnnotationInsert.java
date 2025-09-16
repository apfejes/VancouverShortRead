package src.projects.AnnotationDatabase.libs;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Insert annotation records into the database.
 * @author alirezak
 * @version 1.0
 */
public class PsqlAnnotationInsert {
	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLutils pr = null;
	private PreparedStatement ps_find_new_region = null;
	private PreparedStatement ps_insert_new_region= null;
	private PreparedStatement ps_get_region_id = null;
	private PreparedStatement ps_insert_annotation = null;
	private PreparedStatement ps_get_annotation_id = null;
	private PreparedStatement ps_find_new_annotation = null;

	
	public PsqlAnnotationInsert(Log_Buffer logbuffer, String psql_file, String database) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("Psql Annotation Insert", "$Revision: 3083 $");
			display_version = false;
		}
		pr = new PSQLutils(LB, psql_file, database);	
	}

	
	public void close() {
		pr.close();
		if (ps_find_new_region!= null) {
			PSQLutils.ps_close(ps_find_new_region);
		}
		if (ps_insert_new_region != null) {
			PSQLutils.ps_close(ps_insert_new_region);
		}
		if (ps_get_region_id != null) {
			PSQLutils.ps_close(ps_get_region_id);
		}

		if (ps_insert_annotation != null) {
			PSQLutils.ps_close(ps_insert_annotation);
		}
		if (ps_get_annotation_id != null) {
			PSQLutils.ps_close(ps_get_annotation_id);
		}

	}
	
	


	private void create_ps_insert_new_region() {
		if (ps_insert_new_region == null) {
			String psins = "INSERT INTO regions (chromosome, start_position, end_position) values " +
					"( ?, ?, ?)";
			ps_insert_new_region = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_insert_annotation() {
		if (ps_insert_annotation == null) {
			String psins = "INSERT INTO annotations (annotation_class_id, annotation_display_id, " +
					"annotation_attributes, region_id, source_id) values" +
					"( ?, ?, ?, ?, ?)";
			ps_insert_annotation = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_find_new_region() {
		if (ps_find_new_region == null) {
			String psfns = "SELECT count(region_id) from regions where chromosome = ? " +
				"AND start_position = ? AND end_position= ? ";
			ps_find_new_region = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	
	private void create_ps_find_new_annotation() {
		if (ps_find_new_annotation == null) {
			String psfns = "SELECT count(annotation_id) from annotations where annotation_class_id = ? " +
					"AND annotation_display_id = ? AND region_id = ? AND source_id = ? ";
			ps_find_new_annotation = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_get_region_id() {
		if (ps_get_region_id == null) {
			String psgsi = "SELECT region_id from regions where chromosome = ? " +
				"AND start_position = ? AND end_position = ? ";
			ps_get_region_id = pr.ps_create(psgsi);
		} else {
			return;
		}
	}
	

	private void create_ps_get_annotation_id() {
		if (ps_get_annotation_id == null) {
			String psgsi = "SELECT annotation_id from annotations where annotation_class_id = ? AND annotation_display_id = ? " +
				"AND annotation_attributes = ? AND source_id = ? ";
			ps_get_annotation_id = pr.ps_create(psgsi);
		} else {
			return;
		}
		
	}

	
	
	// ESCA-JAVA0138: ignore too many parametrs
	public void insertAnnotations(ArrayList <AnnotationRecord> annotations, String sourceName, String sourceDetail,  
			String annotationType, String annotationTypeDescription) {

		LB.notice(annotations.size() + " annotations to process");
		int sourceId = getSourceId(sourceName, sourceDetail);
		int annotationClassId = getAnnotationClassId (annotationType, annotationTypeDescription);

		create_ps_insert_new_region();
		create_ps_find_new_region();
		create_ps_get_region_id();
		create_ps_get_annotation_id();
		create_ps_insert_annotation();
		create_ps_find_new_annotation();
		
		
		LB.notice("Set 'BEGIN WORK', locking regions table and inserting new region rows...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);

		w = "LOCK TABLE regions";
		pr.run_SQL(w);
		
		HashMap<String, String> mapUniqueAnnotations = new HashMap<String, String>(annotations.size());

		
		for (AnnotationRecord ann : annotations) {
			String index = ann.toString();
			String anName = ann.getAnnotationName();
			if (anName == null || anName.length() == 0) {
				anName = "NA";
			}
			String indexNoAttr = ann.getChromosome() + "\t" + ann.getStart() + "\t" + ann.getEnd() + "\t" + anName;
			if (!mapUniqueAnnotations.containsKey(indexNoAttr)) {
				mapUniqueAnnotations.put(indexNoAttr, index);
			} 
		}
		LB.notice(mapUniqueAnnotations.size() + " unique annotations will be imported");
		for (String as: mapUniqueAnnotations.values()) {
			//if junction table does not contain a record with those coordinates,
			//LB.debug("importing " + as);
			String[] details = as.split("\t");
			PSQLutils.ps_set_param(ps_find_new_region, 1, details[0]);  //chromosome
			PSQLutils.ps_set_param(ps_find_new_region, 2, Integer.valueOf(details[1]));  //start_position
			PSQLutils.ps_set_param(ps_find_new_region, 3, Integer.valueOf(details[2]));//end_position
			if (PSQLutils.ps_get_count(ps_find_new_region) == 0) {	 	
				PSQLutils.ps_set_param(ps_insert_new_region, 1, details[0]); //chromosome
				PSQLutils.ps_set_param(ps_insert_new_region, 2, Integer.valueOf(details[1])); //start_position
				PSQLutils.ps_set_param(ps_insert_new_region, 3, Integer.valueOf(details[2])); //end_position
				PSQLutils.ps_addBatch(ps_insert_new_region);
			}				
		}
		
		/* exectuing the insertion queries*/
		int[] rows = PSQLutils.ps_executeBatch(ps_insert_new_region);
		int sum = processRows(rows, pr);
		LB.notice("total new regions rows inserted :     " + sum );
		pr.run_SQL("COMMIT WORK");
		
		
		LB.notice("Set 'BEGIN WORK', locking annotations table and inserting new annotations rows...");
		pr.run_SQL("BEGIN WORK");
		pr.run_SQL("LOCK TABLE annotations");

		for (String r :mapUniqueAnnotations.values()) {
			String[] details = r.split("\t");

			PSQLutils.ps_set_param(ps_get_region_id, 1, details[0]); //chromosome
			PSQLutils.ps_set_param(ps_get_region_id, 2, Integer.valueOf(details[1])); //start
			PSQLutils.ps_set_param(ps_get_region_id, 3, Integer.valueOf(details[2])); //end
			int regionId = PSQLutils.ps_get_count(ps_get_region_id);
			if (regionId  == 0) {
				LB.error("the region was not found while it must have been inserted in the previous step");
				LB.die();
			}

			PSQLutils.ps_set_param(ps_find_new_annotation, 1, annotationClassId);
			PSQLutils.ps_set_param(ps_find_new_annotation, 2, details[3]);
			PSQLutils.ps_set_param(ps_find_new_annotation, 3, regionId);
			PSQLutils.ps_set_param(ps_find_new_annotation, 4, sourceId);

			if (PSQLutils.ps_get_count(ps_find_new_annotation) == 0) {	 	
				PSQLutils.ps_set_param(ps_insert_annotation, 1, annotationClassId);
				PSQLutils.ps_set_param(ps_insert_annotation, 2, details[3]);
				PSQLutils.ps_set_param(ps_insert_annotation, 3, details[4]);
				PSQLutils.ps_set_param(ps_insert_annotation, 4, regionId);
				PSQLutils.ps_set_param(ps_insert_annotation, 5, sourceId);
				PSQLutils.ps_addBatch(ps_insert_annotation);
			}

		}
		
		pr.run_SQL("BEGIN WORK");
		rows = PSQLutils.ps_executeBatch(ps_insert_annotation);
		sum = processRows(rows, pr);
		pr.run_SQL("COMMIT WORK");
		LB.notice("total new annotation rows inserted :     " + sum );
	}
	
	private int getAnnotationClassId(String name,
			String description) {
		LB.notice("Checking to see if a new annotation class entry must be made...");
		int annotationClassId = -1;
		String q = "SELECT annotation_class_id FROM annotation_class WHERE name = '" + name + 
									"' and description = '" + description + "'";
		ResultSet rs = pr.select_statement(q);
		if (!PSQLutils.do_next(rs)) {	 									//if it doesn't exist yet
			String ins  = "INSERT INTO annotation_class " +
					"(name, description) values " + "('" + name + "','" + description + "')"; 
			pr.run_SQL(ins);
			LB.notice("new annotation class inserted");
			q = "SELECT annotation_class_id FROM annotation_class WHERE name = '" + name + 
			"' and description = '" + description + "'";
			ResultSet rs2 = pr.select_statement(q);
			PSQLutils.do_next(rs2);
			annotationClassId = PSQLutils.get_field_Integer(rs2, "annotation_class_id");
			PSQLutils.close_resultset(rs2);
		} else {
			annotationClassId = PSQLutils.get_field_Integer(rs, "annotation_class_id");			
		}	
		PSQLutils.close_resultset(rs);
		
		return annotationClassId;

	}


	private int getSourceId(String name, String description) {
		LB.notice("Checking to see if a new source entry must be made...");
		int sourceId = -1;
		String q = "SELECT source_id FROM source WHERE name = '" + name + 
									"' and description = '" + description + "'";
		ResultSet rs = pr.select_statement(q);
		if (!PSQLutils.do_next(rs)) {	 									//if it doesn't exist yet
			String ins  = "INSERT INTO source " +
					"(name, description) values " + "('" + name + "','" + description + "')"; 
			pr.run_SQL(ins);
			LB.notice("new source inserted");
			q = "SELECT source_id FROM source WHERE name = '" + name + 
			"' and description = '" + description + "'";
			ResultSet rs2 = pr.select_statement(q);
			PSQLutils.do_next(rs2);
			sourceId = PSQLutils.get_field_Integer(rs2, "source_id");
			PSQLutils.close_resultset(rs2);
		} else {
			sourceId = PSQLutils.get_field_Integer(rs, "source_id");			
		}	
		PSQLutils.close_resultset(rs);
		return sourceId;
	}




	boolean sourceExist(String name, String description) {
		String q = "SELECT source_id FROM source WHERE name = '" + name + 
									"' and description = '" + description + "'";
		ResultSet rs = pr.select_statement(q);
		if (!PSQLutils.do_next(rs)) {	 									//if it doesn't exist yet
			PSQLutils.close_resultset(rs);
			return false;
		} else {
			PSQLutils.close_resultset(rs);
			return true;
		}	
	}

	private static int processRows(int [] rows, PSQLutils pr) {
		int sum = 0;
		for (int r : rows) {
			if (r == PreparedStatement.EXECUTE_FAILED) {
				LB.error("Prepared statement threw Execute Failed Error...  Rolling Back transaction.");
				String w = "ROLLBACK WORK";
				pr.run_SQL(w);
				LB.die();
			} else if (r == PreparedStatement.SUCCESS_NO_INFO) {
				LB.warning("Execute of prepared statement worked, but no row count available.");
			} else {
				sum += r;
			}
		}
		return sum;
	}
}
