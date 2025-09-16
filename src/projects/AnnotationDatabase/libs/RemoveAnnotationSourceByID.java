package src.projects.AnnotationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Remove an annotation set by id
 * @author alirezak
 * @version 1.0
 */

public class RemoveAnnotationSourceByID {

	/*input variables*/
	private static Integer sourceId;
	private static String psqlFile;
	private static boolean cleanDB = false, cleanDBOnly = false;
	private RemoveAnnotationSourceByID() {}
	private static Log_Buffer LB = null;
	private static PSQLutils psqlUtils;

	private static PreparedStatement psRemoveRegions = null;
	private static PreparedStatement psRemoveAnnotations = null;
	private static String database;


	private static void createPsRemoveRegions() {
		if (psRemoveRegions == null) {
			String psins = "DELETE FROM regions where region_id = ?";
			psRemoveRegions = psqlUtils.ps_create(psins);
		} else {
			return;
		}
	}

	private static void createPsRemoveAnnotations() {
		if (psRemoveAnnotations == null) {
			String psins = "DELETE FROM annotations where annotation_id = ?";
			psRemoveAnnotations = psqlUtils.ps_create(psins);
		} else {
			return;
		}
	}

	/**
	 * Processing command line arguments for program.
	 * 
	 * @param Variables
	 */
	private static void parseInput(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}

		if (Variables.containsKey("clean")) {		
			CommandLine.test_parameter_count(LB, "clean", Variables.get("clean"), 0);
			cleanDB = true;
			LB.notice(" * Clean database");

		} else {
			cleanDB = false;
			LB.notice(" * Do not clean database");
		}	

		if (Variables.containsKey("source_id")) {		
			CommandLine.test_parameter_count(LB, "source_id", Variables.get("source_id"), 1);
			sourceId = Integer.valueOf(Variables.get("source_id"));
		} else {
			if (cleanDB) {
				cleanDBOnly = true;
				LB.notice("cleaning the database only");
			} else {
				LB.notice("source id must be supplied with -source_id flag");
				usage();
			}
		}	

		if (Variables.containsKey("psql")){
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psqlFile = Variables.get("psql");
			LB.notice(" * PSQL conf file    : " + psqlFile);
		} else {
			LB.error("Must specify psql connection configuration file with the -psql flag");
			usage();
		}

		if (Variables.containsKey("db_name")){
			CommandLine.test_parameter_count(LB, "db_name", Variables.get("db_name"), 1);
			database = Variables.get("db_name");
			LB.notice(" * Database name: " + database);
		} else {
			LB.error("Must specify database name with -db_name flag");
			usage();
		}

		/*remove standard ht entries. Then process whatever is left with a warning:*/

		Variables.remove("source_id");
		Variables.remove("psql");
		Variables.remove("clean");
		Variables.remove("db_name");
		
		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
	}

	private static void usage() {
		LB.notice("This program requires the following parameters:");
		LB.notice(" -source_id | <String> | provide a source id.");
		LB.notice(" -psql      | <String> | The location of the psql configuration file to use.");
		LB.notice(" -clean      | <String> | Removes the unused regions.");
		LB.notice(" -db_name   | <String> | the database name as specified in the psql conf file.");
		LB.die();
	}


	/**
	 * Main function for processing Transcriptome data.
	 * 
	 * @param args
	 */
	public static void main(String[] args) {

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parseInput(Variables);									//interprets command line args.

		new CurrentVersion(LB);
		LB.Version("Import Annotations", "$Revision: 3083 $");

		psqlUtils = new PSQLutils(LB, psqlFile, database);
		
		if (cleanDBOnly) {
			cleanDatabase();
			LB.close();
			return;
		}

	
		createPsRemoveAnnotations();
		LB.debug("getting annotationIds of the rows to be deleted");
		String q = "select annotation_id from annotations where source_id = " + sourceId;
		ResultSet rs = psqlUtils.select_statement(q);

		while (PSQLutils.do_next(rs)) {
			PSQLutils.ps_set_param(psRemoveAnnotations, 1, PSQLutils.get_field_Integer(rs, "annotation_id"));
			PSQLutils.ps_addBatch(psRemoveAnnotations);
		}
		PSQLutils.close_resultset(rs);
		psqlUtils.run_SQL("BEGIN WORK");
		psqlUtils.run_SQL("LOCK TABLE annotations");
		LB.debug("deleting rows from annotations table");
		int[] rows = PSQLutils.ps_executeBatch(psRemoveAnnotations);
		int sum = processRows(rows, psqlUtils);
		psqlUtils.run_SQL("COMMIT WORK");
		LB.debug(sum + " rows where deleted from annotations table");
		psqlUtils.run_SQL("DELETE from source where source_id = " + sourceId);
		if(cleanDB) {
			cleanDatabase();
		}
		psqlUtils.close();
		LB.close();
	}

	public static void cleanDatabase() {

		LB.debug("getting information of the the rows in use");
		psqlUtils = new PSQLutils(LB, psqlFile, database);	

		String q = "select annotation_class_id, region_id, source_id " +
		" from annotations";
		ResultSet rs = psqlUtils.select_statement(q);
		ArrayList <Integer> annotationClassIds = new ArrayList <Integer> ();
		ArrayList <Integer> regionIds = new ArrayList <Integer> ();
		ArrayList <Integer> sourceIds = new ArrayList <Integer> ();
		
		while (PSQLutils.do_next(rs)) {
			annotationClassIds.add(PSQLutils.get_field_Integer(rs, "annotation_class_id"));
			regionIds.add(PSQLutils.get_field_Integer(rs, "region_id"));
			sourceIds.add(PSQLutils.get_field_Integer(rs, "source_id"));

		}
		PSQLutils.close_resultset(rs);
		LB.debug("done");
		
		LB.debug("cleaning regions table");
		q = "select region_id from regions ";
		rs = psqlUtils.select_statement(q);
		ArrayList <Integer> allRegionIds = new ArrayList <Integer> ();
		while (PSQLutils.do_next(rs)) {
			allRegionIds.add(PSQLutils.get_field_Integer(rs, "region_id"));
		}
		PSQLutils.close_resultset(rs);
		Collections.sort(regionIds);
		Collections.sort(allRegionIds);
		LB.debug("region ids in use : " + regionIds.size() + "\t" + regionIds.get(0) + "\t" + regionIds.get(1));
		LB.debug("all region ids : " + allRegionIds.size() + "\t" + allRegionIds.get(0) + "\t" + allRegionIds.get(1));
		ArrayList <Integer> voidRegions = setDiff(allRegionIds, regionIds); // setDiff (A, B) computes A-B
		String ids = "";
		createPsRemoveRegions();
		for (int id:voidRegions) {
			PSQLutils.ps_set_param(psRemoveRegions, 1, id);
			PSQLutils.ps_addBatch(psRemoveRegions);
		}
		PSQLutils.close_resultset(rs);
		psqlUtils.run_SQL("BEGIN WORK");
		psqlUtils.run_SQL("LOCK TABLE regions");
		int[] rows = PSQLutils.ps_executeBatch(psRemoveRegions);
		int sum = processRows(rows, psqlUtils);
		psqlUtils.run_SQL("COMMIT WORK");
		LB.debug(sum + " rows where deleted from region table");
		
		LB.debug("cleaning annotation_class table");
		q = "select annotation_class_id from annotation_class";
		rs = psqlUtils.select_statement(q);
		ArrayList <Integer> allAnnotationClassIds = new ArrayList <Integer> ();
		while (PSQLutils.do_next(rs)) {
			allAnnotationClassIds.add(PSQLutils.get_field_Integer(rs, "annotation_class_id"));
		}
		PSQLutils.close_resultset(rs);
		Collections.sort(annotationClassIds);
		Collections.sort(allAnnotationClassIds);
		ArrayList <Integer> voidAnnotationIds = setDiff(allAnnotationClassIds, annotationClassIds); // setDiff (A, B) computes A-B
		if (voidAnnotationIds.size() != 0){
			ids = "";
			for (int i:voidAnnotationIds) {
				if (ids.length() == 0) {
					ids = String.valueOf(i);
				} else {
					ids += "," + i;
				}	
			}
			q = "delete from annotation_class where annotation_class_id in (" + ids + ")";
			psqlUtils.run_SQL("BEGIN WORK");
			psqlUtils.run_SQL("LOCK TABLE annotations");
			int dr = psqlUtils.run_SQL(q);
			psqlUtils.run_SQL("COMMIT WORK");
			LB.debug(dr + " rows where deleted from annotaion_class table");
		} else {
			LB.debug("0 rows where deleted from annotaion_class table");

		}
		
		
		LB.debug("cleaning source table");
		q = "select source_id from source";
		rs = psqlUtils.select_statement(q);
		ArrayList <Integer> allSourceIds = new ArrayList <Integer> ();
		while (PSQLutils.do_next(rs)) {
			allSourceIds.add(PSQLutils.get_field_Integer(rs, "source_id"));
		}
		PSQLutils.close_resultset(rs);
		Collections.sort(sourceIds);
		Collections.sort(allSourceIds);
		ArrayList <Integer> voidSourceIds = setDiff(allSourceIds, sourceIds); // setDiff (A, B) computes A-B
		if (voidSourceIds.size() != 0){
			ids = "";
			for (int i:voidSourceIds) {
				if (ids.length() == 0) {
					ids = String.valueOf(i);
				} else {
					ids += "," + i;
				}	
			}
			q = "delete from source where source_id in (" + ids + ")";
			psqlUtils.run_SQL("BEGIN WORK");
			psqlUtils.run_SQL("LOCK TABLE source");
			int dr = psqlUtils.run_SQL(q);
			psqlUtils.run_SQL("COMMIT WORK");
			LB.debug(dr + " rows where deleted from source table");
		} else {
			LB.debug("0 rows where deleted from source table");

		}

		psqlUtils.close();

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

	@SuppressWarnings("unused")
	private static ArrayList<Integer> setDiff2(
			ArrayList<Integer> setA,
			ArrayList<Integer> setB) {
		//setA and setB are sorted, return setA - setB
		ArrayList<Integer> res = new ArrayList<Integer> ();
		int j = 0;
		for (int i:setA) {
			while (j < setB.size() && i > setB.get(j)){
				j++;
			}
			if (j == setB.size() || i < setB.get(j) ) {
				res.add(i);
			}
		}
		return res;
	}

	private static ArrayList<Integer> setDiff(
			ArrayList<Integer> setA,
			ArrayList<Integer> setB) {
		//setA and setB are sorted, return setA - setB
		ArrayList<Integer> res = new ArrayList<Integer> ();
		HashSet <Integer> h = new HashSet <Integer> (setB);
		
		for (int i:setA) {
			if (!h.contains(i)){
				res.add(i);
			}
		}
		return res;
	}

}
