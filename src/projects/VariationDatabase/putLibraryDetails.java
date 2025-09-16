package src.projects.VariationDatabase;

import java.io.*;
import java.util.ArrayList;
import java.util.HashMap;


import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.objects.Library;

/**
 * LibraryDetails is a script for modifying details about a library record in the Variation Database
 * @author afejes
 * @version $Revision: 3403 $
 */

public class putLibraryDetails {

	private static Log_Buffer LB = null;
	private static String psql_file;	
	private static String db_name;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
	}
	
	
	private putLibraryDetails() {}
	
	public static void main(String[] args) {

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		
		// open up standard input
		BufferedReader br = new BufferedReader(new InputStreamReader(System.in));
		String LibraryName = null;

		new CurrentVersion(LB);
		LB.Version("LibrairyDetails", "$Revision: 3403 $");

		LB.query("Enter the name of the library you wish to update : ");
		try {
			LibraryName = br.readLine();
		} catch (IOException ioe) {
			LB.error("IO error trying to read library name!");
			LB.die();
		}

		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		PSQLroutines pr = new PSQLroutines(LB, psql_file, db_name);
		Library a = pr.get_library_info(LibraryName);
		String temp = null;
		/*private static String[] fields  = {
		"library_id", "name", "seq_type", "read_length", "read_length_alt", 
		"sample_type", "sample_desc", "sample_cell_type"};*/
		
		
		//TODO: Have to handle case where there is more than one library with the same name.
		

		LB.notice("Library ID : " + a.get_Library_id());
		LB.notice("Library Name : " + a.get_Name());

		LB.query("Read Length [" + a.get_Read_length() + "] : ");
		temp = get_line(br);
		if (temp.compareTo("") != 0) {
			int t = Integer.valueOf(temp);
			if (a.get_Read_length() != t) {
				a.set_Read_length(t);
			}
		}
		LB.query("Read Length Alt [" + a.get_Read_length_alt() + "] : ");
		temp = get_line(br);
		if (temp.compareTo("") != 0) {
			int t = Integer.valueOf(temp);
			if (a.get_Read_length_alt() != t) {
				a.set_Read_length_alt(t);
			}
		}

		LB.query("Reference [" + a.get_Reference() + "] : ");
		temp = get_line(br);

		if ((a.get_Reference() != null && a.get_Reference().compareTo(temp) != 0) || temp.compareTo("") != 0 ){
			a.set_reference(temp);
		}

		temp = "";
		boolean c_temp = a.get_Cancer();
		LB.query("Is this sample cancer derived? (Y/N) " + (c_temp ? "[Y] :" : "[N] :"));
		while (!temp.equalsIgnoreCase("N") && !temp.equalsIgnoreCase("Y")) {
			temp = get_line(br);
		}
		if (temp.equalsIgnoreCase("y")) {
			c_temp = true;
		} else {
			c_temp = false;
		}
		
		if (c_temp){
			a.set_cancer(c_temp);
		}
 	
		LB.query("Location of Files [" + a.get_file_location() + "] : ");
		temp = get_line(br);

		if ((a.get_file_location() != null && a.get_file_location().compareTo(temp) != 0) || temp.compareTo("") != 0 ){
			a.set_file_location(temp);
		}
		
		
		LB.query("Contact address [" + a.get_contact() + "] : ");
		temp = get_line(br);

		if ((a.get_contact() != null && a.get_contact().compareTo(temp) != 0) || temp.compareTo("") != 0 ){
			a.set_contact(temp);
		}

		LB.query("DNA/RNA prep protocol [" + a.get_protocol() + "] : ");
		temp = get_line(br);

		if ((a.get_protocol() != null && a.get_protocol().compareTo(temp) != 0) || temp.compareTo("") != 0 ){
			a.set_protocol(temp);
		}
		
		
		LB.query("Sample Cell type [" + a.get_cell_line() + "] : ");
		temp = get_line(br);

		c_temp = a.get_cell_line();
		LB.query("Is this sample derived from a cell line ? (Y/N) " + (c_temp ? "[Y] :" : "[N] :"));
		while (!temp.equalsIgnoreCase("N") && !temp.equalsIgnoreCase("Y")) {
			temp = get_line(br);
		}
		if (temp.equalsIgnoreCase("y")) {
			a.set_cell_line(true);
		} 

		boolean success = pr.set_library_info(a);

		if (success) {
			LB.notice("Record Updated");
		} else {
			LB.notice("Record failed to update");
		}
		
		pr.close();
		LB.close();

	}

	public static String get_line (BufferedReader br) {
		String t = null;
		try {
			t = br.readLine();
		} catch (IOException io) {
			LB.error(io.getMessage());
		}
		if (t == null) {
			LB.error("null recorded");
		}
		return t;
	}
	
	
	
}
