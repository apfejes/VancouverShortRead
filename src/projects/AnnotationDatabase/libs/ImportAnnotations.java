package src.projects.AnnotationDatabase.libs;

import java.util.ArrayList;
import java.util.HashMap;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.AnnotationDatabase.iterators.GenericAnnotationIterator;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.Utilities.Utils;



/**
 * Import annotations script
 * @author alirezak
 * @version 1.0
 */
// ESCA-JAVA0100:  ignore too many functions
public class ImportAnnotations {

	/*input variables*/
	private static String format;
	private static String sourceInfoFile;
	private static String typeName;
	private static String typeDescription;
	private static String inputFile;
	private static String psqlFile;
	private static String database;
	
	private ImportAnnotations() {}
	private static Log_Buffer LB = null;
	private static boolean processDir = false;
	private static boolean augment = false;
	


	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_ANNOT_INFO_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_ANNOT_TYPE_NAME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_FORMAT			[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PROCESS_DIR		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_ANNOT_TYPE_DESC		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_ANNOT_AUGMENT [ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile	= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		database	= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		inputFile  	=					pi.get(ParseInput.PARAM_IN_FILE			[ParseInput.FIELD_NAME]);
		format		= 					pi.get(ParseInput.PARAM_FORMAT			[ParseInput.FIELD_NAME]);
		typeName	= 					pi.get(ParseInput.PARAM_ANNOT_TYPE_NAME	[ParseInput.FIELD_NAME]);
		processDir	=					Boolean.valueOf(pi.get(ParseInput.PARAM_PROCESS_DIR		[ParseInput.FIELD_NAME]));
		typeDescription			= 		pi.get(ParseInput.PARAM_ANNOT_TYPE_DESC			[ParseInput.FIELD_NAME]);
		sourceInfoFile	= 		pi.get(ParseInput.PARAM_ANNOT_INFO_FILE			[ParseInput.FIELD_NAME]);
		augment = Boolean.valueOf(pi.get(ParseInput.PARAM_ANNOT_AUGMENT	[ParseInput.FIELD_NAME]));
	}


	/**
	 * Main function for importing annotations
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
		assert(Variables != null);
		parse_input(Variables);									//interprets command line args.
		
		new CurrentVersion(LB);
		LB.Version("Import Annotations", "$Revision: 3083 $");

		Tuple <String, String> t = parseSourceInforFile(sourceInfoFile);
		String sourceName = t.get_first();
		String sourceDescription = t.get_second();
		PsqlAnnotationInsert psqlai = new PsqlAnnotationInsert (LB, psqlFile, database);
		
		if (psqlai.sourceExist(sourceName, sourceDescription)) {

			if (!augment){
				LB.error("The annotation source already exist in the database");
				LB.error("Importing annotations aborted");
				psqlai.close();
				LB.die();
			}
			LB.warning("The annotation source already exist in the database. Will augment the new annotation to the existing set.");
			
		}


		ArrayList <String> files = new ArrayList <String> ();
		
		if (processDir){
			for (String f:Utils.getFilesInDir(inputFile)){
				files.add(inputFile+"/"+f);
			}
		} else {
			files.add(inputFile);
		}
		
		for (String file:files){
			GenericAnnotationIterator gai = new GenericAnnotationIterator(LB, format, file);
			ArrayList<AnnotationRecord> annotVector = new ArrayList<AnnotationRecord>();
			int count = 0;
			int batch = 0;
			AnnotationRecord ann = null;
			LB.notice("Processing " + file);
			while ((ann = gai.next()) != null) {
				annotVector.add(ann);
				count += 1;
				if (count % 5000000 == 0) {
					psqlai.insertAnnotations(annotVector, sourceName, sourceDescription, typeName, typeDescription);
					annotVector.clear();
					batch += 1;
					LB.notice("Batch " + batch + " of annotations inserted.");
				}
			}
			LB.notice("Inserting remaining (" + annotVector.size() + ") annotations to DB");
			psqlai.insertAnnotations(annotVector, sourceName, sourceDescription, typeName, typeDescription);
			annotVector.clear();
		}
		psqlai.close();
		LB.close();
	}


	private static Tuple<String, String> parseSourceInforFile(
			String file) {
		/**
		 * #format: sourceName	description
		 */
		FileIn in = new FileIn (LB, file, "\t", true);
		String [] line = null;
		while ( (line = in.get_next() ) != null) {
			if (line[0].startsWith("#") ) {
				//this is a comment
				continue;
			}
			if (line.length < 2) {
				LB.error("incorrect soure information file format");
				LB.die();
			}
			break;
		}
		if (line == null) {
			return null;
		}
		return new Tuple <String, String> (line[0], line[1]);
	}
}
