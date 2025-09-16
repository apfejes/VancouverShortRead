package src.projects.VariationDatabase;

import java.io.BufferedReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;

import src.projects.VariationDatabase.Iterators.GenericIndelIterator;
import src.projects.VariationDatabase.libs.PsqlIndelLocationInsert;



/**
 * Script for Importing Annotations
 * @author VSRAP
 * @version $Revision: 3466 $
 */
public class importIndelAnnotations {

	private static Log_Buffer LB = null;
	private static String input_file = null;
	private static String psql_file = null;
	private static String db_name = null;
	private static String dataset_name = null;
	private static String format = null;
	private static String description = null;
	
	private importIndelAnnotations() {}
	
	
	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}
		if (Variables.containsKey("dataset")) {
			CommandLine.test_parameter_count(LB, "dataset", Variables.get("dataset"), 1);
			dataset_name = Variables.get("dataset");
			LB.notice(" * Dataset name      : " + dataset_name);
		} else {
			LB.error("The name of the dataset must be provided for insertion in the annotation lookup table" );
			usage();
		}
		
		if (Variables.containsKey("format")) {
			CommandLine.test_parameter_count(LB, "format", Variables.get("format"), 1);
			format = Variables.get("format");
			LB.notice(" * Format type       : " + format);
		} else {
			LB.error("The type of format for the annotation source must be provided" );
			usage();
		}
		
		
		if (Variables.containsKey("input_file")) {
			CommandLine.test_parameter_count(LB, "input_file", Variables.get("input_file"), 1);
			input_file = Variables.get("input_file");
			LB.notice(" * Input file        : " + input_file);
		} else { 
			LB.error("An input file must be supplied with the -input_file flag" );
			usage();
		}

		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file= Variables.get("psql");
			LB.notice(" * PSQL config file  : " + psql_file);
		} else { 
			LB.error("A psql config file must be supplied with the -psql flag" );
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
		
		if (Variables.containsKey("description")) {
			CommandLine.test_parameter_count_min(LB, "description", Variables.get("description"), 1);
			description = Variables.get("description");
			description = description.replaceAll(",", " ");
			LB.notice(" * Description       : '" + description + "'");
		} else {
			LB.error("A description of the dataset must be provided for insertion in the annotation lookup table" );
			usage();
		}
		
		
		Variables.remove("dataset");
		Variables.remove("description");
		Variables.remove("input_file");
		Variables.remove("psql");
		Variables.remove("db_name");
		Variables.remove("format");
		

		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
	}

	public static void usage() {
		LB.notice("This program requires the following parameters:");
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.notice("-dataset");
		LB.notice("-input_file");
		LB.notice("-format");
		LB.notice("-description");
		LB.die();
	}

	public static void main(String[] args) {

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Indel Annotations Import", "$Revision: 3466 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);									//interprets command line args.
		PsqlIndelLocationInsert psqlli = new PsqlIndelLocationInsert(LB, psql_file, db_name);
		
		GenericIndelIterator gsi = new GenericIndelIterator(LB, format, input_file);

		ArrayList<Indel> Loc = new ArrayList<Indel>();

		int count = 0;
		LB.notice("Reading in Annotations");
		int xlat_id = psqlli.get_annotation_xlat_id(dataset_name);
		psqlli.update_annotation_desc(xlat_id, description);
		
		Indel indel = null;
		
		while(gsi.hasNext()){
			indel = gsi.next();
			Loc.add(indel);
			count ++;
			if (count % 100000 == 0) {
				psqlli.InsertIndelLocations(Loc, xlat_id);
				Loc.clear();
			}
		}
		

		psqlli.InsertIndelLocations(Loc, xlat_id);		
		LB.notice("Insert annotations to DB complete.");
		
		psqlli.vacuum();
		Loc.clear();
		LB.close();
	}

	public static String get_line (BufferedReader br) {
		String t = null;
		try {
			t = br.readLine();
		} catch (IOException io) {
			LB.notice(io.getMessage());
		}
		if (t == null) {
			LB.notice("null recorded");
		}
		return t;
	}
	
}
