package src.projects.Transcript_DB.Queries;

import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;
import java.util.Vector;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * GetJunctionReads is a template utility for generating a spreadsheet outline
 * for contents of the junction database.
 * 
 * @author alirezak
 * @version $Revision: 2929 $
 */
public class GetJunctionReads {
	
	private static String psql_file;
	private static Log_Buffer LB = null;
	private static String outputPath;
	private static String name;


	private GetJunctionReads() {}
	
	/**
	 * Processing command line arguments for program.
	 * 
	 * @param Variables
	 *            Command line arguments: input path, output path, Species,
	 *            Chromosome(s), min indel percent, min indel observed.
	 */
	private static void parseInput(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}

		
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL config file  : " + psql_file);
		} else {
			LB.error("Must specify psql config file with the -psql flag");
			usage();
		}
			
		if (Variables.containsKey("name")) {		
			CommandLine.test_parameter_count(LB, "name", Variables.get("name"), 1);
			name =Variables.get("name");
		} else {
			LB.notice("file names must be supplied with -name flag");
			usage();
		}	

		if (Variables.containsKey("output")) {		
			CommandLine.test_parameter_count(LB, "output", Variables.get("output"), 1);
			outputPath = Variables.get("output");
			if (!outputPath.endsWith(System.getProperty("file.separator"))) {
				outputPath = outputPath.concat(System.getProperty("file.separator"));
			}
			LB.notice("Log File: " + outputPath + name  + ".log");
			LB.addLogFile(outputPath + name  + ".log");
		} else {
			LB.error("An output directory must be supplied with the -output flag" );
			usage();
		}	

		
		/*remove standard ht entries. Then process whatever is left with a warning:*/

		Variables.remove("psql");	
		Variables.remove("output");
		Variables.remove("name");
		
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
		LB.notice(" -psql          | <String> | The location of the psql configuration file to use.");
		LB.notice(" -output        | <String> | provide a valid path for the output.");
		LB.notice(" -name          | <String> | Provides an identifier at the start of each file name.");
		LB.die();
	}

	private static void getJunctionReads(PSQLroutines pr){
			
		/*
		 * select chromosome, start_position, end_position, 
  				o1.read_count as "library1",
  				o2.read_count as "library2" 
			from junctions as j 
  				left join junction_observations as o1 on (j.junction_id = o1.junction_id and o1.library_id = 1) 
  				left join junction_observations as o2 on (j.junction_id = o2.junction_id and o2.library_id = 2)
  				 
		*/
		String q1 = "select distinct a.library_id from library as a, junction_observations as b where a.library_id = b.library_id";
		ResultSet r1 = pr.select_statement(q1);
		
		String subQ1 = "SELECT chromosome, start_position, end_position, ";
		String subQ2 = " FROM junctions AS j ";
		int i = 1;
		Vector <String> Vname = new Vector<String>();
		
		while (PSQLutils.do_next(r1)){
			int libraryId = PSQLutils.get_field_Integer(r1,"library_id");
			String libraryName = getLibraryName (pr, libraryId);
			Vname.add(libraryName);
			if (libraryName == null){
				LB.error("library record with id: " + libraryId + " does not exist");
				continue;
			}
			subQ1 += " o"+i+".read_count as "+ libraryName + ",";
			subQ2 += " LEFT JOIN junction_observations as o" + i + " " +
					"on (j.junction_id = o" + i + ".junction_id and o" + i + ".library_id = " + libraryId + ")" ;
			i++;
		}	
		PSQLutils.close_resultset(r1);
		subQ1 = subQ1.substring(0, subQ1.length() - 2);		
		String q2 = subQ1 + subQ2;
		LB.notice(q2);
		FileOut out = new FileOut(LB, outputPath+"/"+name+".query", false);
		out.writeln(q2);
		out.close();
		ResultSet r2 = pr.select_statement(q2);

		out = new FileOut(LB, outputPath+"/"+name+".result", false);
		String str = "chromosome\tstart_position\tend_position";
		for (String s : Vname){
			str += "\t" + s;
		}
		out.writeln(str);
		while (PSQLutils.do_next(r2)){
			str = 		PSQLutils.get_field_String(r2,"chromosome") + "\t" + 
						PSQLutils.get_field_Integer(r2,"start_position") + "\t" + 
						PSQLutils.get_field_String(r2,"end_position");
			for (int j = 4; j < Vname.size() + 4; j++){
				str += "\t" + PSQLutils.get_field_Integer(r2, j);
			}
			out.writeln(str);
		}
		PSQLutils.close_resultset(r2);
		out.close();
	}
	
	private static String getLibraryName(PSQLroutines pr, int libraryId) {
		String q = "SELECT name from library where library_id = " + libraryId;
		ResultSet r = pr.select_statement(q);
		PSQLutils.do_next(r);
		return PSQLutils.get_field_String (r,"name");
	}

	/**
	 * Main function for processing Transcriptome data.
	 * 
	 * @param args
	 */
	public static void main(String[] args) {

		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: ignore adding system out to printstream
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
		LB.Version("Get Junction Reads", "$Revision: 2929 $");
		PSQLroutines pr = new PSQLroutines(LB, psql_file, "TranscriptDb");
		
		getJunctionReads(pr);
		
		pr.close();
		LB.close();
	}

}
