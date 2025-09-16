package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Time;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.Iterators.GenericIndelIterator;
import src.projects.VariationDatabase.libs.Concordance;
import src.projects.VariationDatabase.libs.IndelsInRegion;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.objects.EnsemblMaps;

/**
 * gets a list of indels on an exrenal file and annotate them (coding, non-coding, cancer_count, normal_count, in_dbsnp)
 * @author alirezak
 * @version 1.0
 */
public class annotateExternalIndels {
	private annotateExternalIndels() {}

	private static String psqlFile;
	private static String confFile;
	private static String inputFile;
	private static String outFile;
	private static String dbName;
	private static String format;
	private static String dbsnpVer;
	private static int window;
	private static boolean useDB;

	private static Log_Buffer LB = null;
	private static PSQLutils psql = null;



	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_FORMAT		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_USEDB		[ParseInput.FIELD_NAME]);			
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_DBSNP_VERS	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_WINDOW		[ParseInput.FIELD_NAME]);
		}
	};

	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		confFile 	= 					pi.get(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		dbName		= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		format		= 					pi.get(ParseInput.PARAM_FORMAT		[ParseInput.FIELD_NAME]);
		inputFile 	= 					pi.get(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		outFile 	= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]);
		dbsnpVer 	= pi.get(ParseInput.PARAM_DBSNP_VERS	[ParseInput.FIELD_NAME]);
		dbsnpVer = dbsnpVer.replace('_', ',');
		window		= Integer.valueOf(	pi.get(ParseInput.PARAM_WINDOW		[ParseInput.FIELD_NAME]));
		useDB		= Boolean.valueOf(	pi.get(ParseInput.PARAM_USEDB		[ParseInput.FIELD_NAME]));

	}


	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		psql = new PSQLutils(LB, psqlFile, dbName);
		Concordance.setLB(LB);
		//get library ids
		Ensembl ens = Ensembl.init(LB, "human", confFile, "A");	// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);

		ArrayList <Indel> indels = getIndelsFromFile(inputFile, format);
		
		/* process indels */
		
		long start = System.currentTimeMillis();
		FileOut ifo = new FileOut(LB, outFile, false);
		LB.notice(" * Processing Indels");
		IndelsInRegion.setPSQLutils(psql);
		if (indels.size() == 0) {
			ifo.writeln("no indel records found in the database for the current library");
		} else {
			//LB.debug(indels.size() + " indels found in library " + library_id[0] + " chr " + chr_name);
			if (useDB){
				for (Indel i : indels) {
					Tuple<Integer, Integer> counts = IndelsInRegion.getCountSimple(i);
					i.setCancerCount(counts.get_first());
					i.setNormalCount(counts.get_second());
				}
			}
			ArrayList<String> indelsAnno = IndelsInRegion.annotationIndels(indels, map, false, dbsnpVer, window);
			indels.clear();

			//ifo.writeln();
			ifo.writeln(Indel.header() + "\tDbsnp\tAligner\tIndel.Caller");
			for (String i : indelsAnno) {
				ifo.writeln(i);
			}
			indelsAnno.clear();
		}
		ifo.close();
		LB.notice("time taken:" + Time.TimeTaken(start));
		psql.close();	
		LB.close();

	}


	// ESCA-JAVA0138:
	private static ArrayList<Indel>  getIndelsFromFile(
			String fileName, String format) {
		GenericIndelIterator gsi = new GenericIndelIterator(LB, format, fileName);
		ArrayList <Indel> indels = new ArrayList <Indel> ();
		while (gsi.hasNext()) {
			indels.add(gsi.next());
		}
		gsi.close();
		return indels;
	}


	

}
