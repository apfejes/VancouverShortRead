package src.projects.VariationDatabase.Util;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;


/**
 * A script to populate the sample table in the Variation database via an input file that gives the sample information for each library.
 * The sample information for each library includes: protocol, tissue, type, sub_type and location (of the tumor).  
 * @author afejes
 * @version $Revision: 3427 $
 *
 */
public class AssignSampleDetails {

	private static Log_Buffer LB = null;
	private static String psql_file = null;
	private static String db_name = null;
	
	private AssignSampleDetails() {}
	
	private static String libraryTable = "library";
	private static String input_file;

	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

	
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL conf file    : " + psql_file);
		} else {
			LB.error("Must specify psql connection configuration file with the -psql flag");
			usage();
		}
		
		if (Variables.containsKey("db_name")) {
			CommandLine.test_parameter_count(LB, "db_name", Variables.get("db_name"), 1);
			db_name = Variables.get("db_name");
			LB.notice(" * PSQL Database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -db_name flag");
			usage();
		}

		if (Variables.containsKey("input_file")) {
			CommandLine.test_parameter_count(LB, "input_file", Variables.get("input_file"), 1);
			input_file = Variables.get("input_file");
			LB.notice(" * Input file name : " + input_file);
		} else {
			LB.error("Must specify the input file with the -input_file flag");
			usage();
		}

		Variables.remove("psql");
		Variables.remove("db_name");
		Variables.remove("input_file");
		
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
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.notice("-input_file");
		LB.die();
	}
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version(" Fix - Update Chromosome Names", "$Revision: 3427 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
	
		
		PSQLutils psql_db = new PSQLutils(LB, psql_file, db_name);
		PreparedStatement ps = psql_db.ps_create("INSERT INTO sample (tissue, type, sub_type, location) VALUES (?, ?, ?, ?) RETURNING sample_id");
		FileIn in = new FileIn (LB, input_file, "\t", true);
		String [] line;
		while ((line = in.get_next())!=null){
			if (line[0].startsWith("#")){
				continue;
			}
			//format: lib_name	tissue:type:sub_type:location:protocol eg. GSM554094	prostate:adenocarcinoma:Gleason score 7:prostate:RNA-Seq
			if (line.length < 2){
				LB.error("expecting at least two fields in each line");
				LB.die();
			}
			ResultSet rs = psql_db.select_statement("select library_id from " + libraryTable + " where name ='"+line[0]+"'");
			if (!PSQLutils.do_next(rs)){
				LB.warning(line[0] + " library does not exist in the database. Skipping!");
				PSQLutils.close_resultset(rs);
				continue;
			}
			PSQLutils.close_resultset(rs);
			String ll[] = line[1].split(":");
			if (ll.length != 5){
				LB.error("invalid format in specifying the source information (expecting: tissue:type:sub_type:location:protoco) " + line[1] );
				LB.die();
			}
			String tissue = ll[0];
			String type = ll[1];
			String subType = ll[2];
			String location = ll[3];
			String protocol = ll[4];
			psql_db.run_SQL("Update " + libraryTable + " set protocol = '" + protocol + "' where name ='" + line[0] + "'");
			
			PSQLutils.ps_set_param(ps, 1, tissue);
			PSQLutils.ps_set_param(ps, 2, type);
			PSQLutils.ps_set_param(ps, 3, subType);
			PSQLutils.ps_set_param(ps, 4, location);
			rs = PSQLutils.ps_get_resultset(ps);
			int sampleId = -1;
			if (PSQLutils.do_next(rs)){
				sampleId = PSQLutils.get_field_Integer(rs, 1);
			} else {
				LB.error("unable to imported the last entry in the sample table");
				LB.die();
			}
			PSQLutils.close_resultset(rs);
			psql_db.run_SQL("Update " + libraryTable + " set sample_id = " + sampleId + " where name ='" + line[0] + "'");
			LB.notice("sample information successfully inserted for " + line[0]);
		}
		PSQLutils.close_preparedstatement(ps);
		psql_db.close();
		LB.close();
	}
	
}
