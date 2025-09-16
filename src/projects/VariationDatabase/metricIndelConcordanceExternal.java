package src.projects.VariationDatabase;


import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.lib.objects.IndelCoordinates;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.Iterators.GenericIndelIterator;
import src.projects.VariationDatabase.libs.Concordance;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;

// ESCA-JAVA0100:
/**
 * This class looks to find the concordance between Indels in one or more
 * libraries and those listed in the annotations table for dbsnp
 * 
 * @author afejes
 * @version $Revision: 3677 $
 */
public class metricIndelConcordanceExternal {

	private metricIndelConcordanceExternal() {}
	
	private static String psql_file;
	private static String db_name;
	private static String[] samples;
	private static String format;
	private static int min_obs;
	private static int dbsnp_ver;
	private static float min_percent;
	private static int window;
	private static int minQuality;
	
	
	
	private static final int PERCENT = 100;

	
	private static Log_Buffer LB = null;
	private static PSQLutils psql = null;
	private static PSQLroutines psqlr = null;
	
	
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_FORMAT		[ParseInput.FIELD_NAME]);
		
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINOBS		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DBSNP_VER	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_WINDOW		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MIN_QUAL	[ParseInput.FIELD_NAME]);

	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		db_name		= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		format		= 					pi.get(ParseInput.PARAM_FORMAT		[ParseInput.FIELD_NAME]);
		samples 	= 					pi.get(ParseInput.PARAM_SAMPLES		[ParseInput.FIELD_NAME]).split(",");		
		min_obs	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS		[ParseInput.FIELD_NAME]));
		min_percent = Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT	[ParseInput.FIELD_NAME]));
		dbsnp_ver 	= Integer.valueOf(	pi.get(ParseInput.PARAM_DBSNP_VER	[ParseInput.FIELD_NAME]));
		window		= Integer.valueOf(	pi.get(ParseInput.PARAM_WINDOW		[ParseInput.FIELD_NAME]));
		minQuality	= Integer.valueOf(	pi.get(ParseInput.PARAM_MIN_QUAL	[ParseInput.FIELD_NAME]));
 
	}
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("QC_known_SNP_ratio", "$Revision: 3677 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		psql = new PSQLutils(LB, psql_file, db_name);
		psqlr = new PSQLroutines(LB, psql);
		Concordance.setLB(LB);
		//get library ids
		for (String l : samples) {

			Tuple <ArrayList <IndelCoordinates> , ArrayList <IndelCoordinates> > obsIndels = getIndelsFromFile(l, format, min_obs, 
																							min_percent, minQuality);
			ArrayList <IndelCoordinates> obsInsertions = obsIndels.get_first();
			ArrayList <IndelCoordinates> obsDeletions = obsIndels.get_second();
			
			Tuple<Integer, Integer> r = Concordance.getConcordanceInserts(psql, obsInsertions, dbsnp_ver , window);
			LB.notice("Library:" + l);
			LB.notice("\ttype\tin dbsnp\tnot in dbsnp\tconcordance\t[aligner details]");
			LB.notice("\tins\t" + r.get_first() 
					+ "\t" + r.get_second()
					+ "\t" 
					+ Utilities.DecimalPoints(((double)r.get_first()/(double)(r.get_second()+r.get_first()))*PERCENT, 2) + "%"
					);

			Tuple<Integer, Integer> r2 = Concordance.getConcordanceDeletions(
					psql, obsDeletions, dbsnp_ver , window);

			LB.notice("\tdel\t" + r2.get_first()
					+ "\t" + r2.get_second()
					+ "\t" 
					+ Utilities.DecimalPoints(((double)r2.get_first()/(double)(r2.get_second()+r2.get_first()))*PERCENT, 2) + "%"
					);
			LB.notice("\tsum\t" + (r.get_first() + r2.get_first())
					+ "\t" + (r.get_second() + r2.get_second()) 
					+ "\t"
					+ Utilities.DecimalPoints(((double)(r.get_first() + r2.get_first())/
							(double)(r.get_first() + r.get_second() + r2.get_second() + r2.get_first()))*PERCENT, 2) + "%");


		}
		psqlr.close();
		psql.close();			
		LB.close();
		psqlr.close();
		psql.close();	
		LB.close();

	}


	// ESCA-JAVA0138:
	private static Tuple<ArrayList<IndelCoordinates>, ArrayList<IndelCoordinates>> getIndelsFromFile(
			String fileName, String format, int min_obs, float min_percent, int min_quality) {
		
		GenericIndelIterator gsi = new GenericIndelIterator(LB, format, fileName);
		ArrayList <IndelCoordinates> obsInsertions = new ArrayList <IndelCoordinates> ();
		ArrayList <IndelCoordinates> obsDeletions = new ArrayList <IndelCoordinates> ();
		int count = 0, filtered = 0;
		while (gsi.hasNext()) {
			Indel s = gsi.next();
			float percentage = (float) (s.getIndelCov()) / (float) (s.getIndelCov() + s.getRefCov());
			if (s.getIndelCov() < min_obs || percentage < min_percent || 
				((s.getQuality() < min_quality )) ) {
				filtered ++;
				//LB.debug(s.toString());
				continue;
			}
			count ++;
			IndelCoordinates i = new IndelCoordinates (s.getID(), s.getIndelType(), s.getChromosome(), 
														s.getRegionStart(), s.getRegionEnd());
			if (s.getIndelType() == Indel.INSERT) {
				obsInsertions.add(i);
			} else {
				obsDeletions.add(i);
			}
		}
		LB.debug("indels read: " + count + " filtered:" + filtered);
		return new Tuple <ArrayList<IndelCoordinates>, ArrayList<IndelCoordinates>>  (obsInsertions, obsDeletions);
	}
	
}
