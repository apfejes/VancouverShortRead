package src.lib.ioInterfaces;

import java.io.BufferedWriter;
import java.io.FileNotFoundException;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;

import src.lib.Utilities;


/**
 * Example usage of HTML file:
 * HTMLOut ho = new HTMLOut(LB, "/projects/afejes/temp/index.html");
 * ArrayList<String> head = new ArrayList<String>();
 * head.add("<link rel=\"stylesheet\" type=\"text/css\" href=\"my.css\" />");
 * ho.head(head);
 * ho.p("Some Text");
 * ho.close();
 * 
 * 
 * 
 * @version $Revision: 3554 $
 * @author 
 */
public class HTMLOut {
	
	private static boolean display_version = true;
	private BufferedWriter bw;
	private Log_Buffer LB;
	private String filename;
	private boolean in_table = false;
	
	
	/**
	 * 
	 * @param log_file
	 * @param file
	 *            File name 
	 */
	public HTMLOut(Log_Buffer log_file, String file) {
		LB = log_file;
		filename = file;
		if (display_version) {
			LB.Version("HTMLOut", "$Revision: 3554 $");
			display_version = false;
		}
		try {
			bw = new BufferedWriter(new FileWriter(filename));
		} catch (FileNotFoundException E) {
			LB.error("File Not Found : " + filename);
			LB.die();
		} catch (IOException io) {
			LB.error("Couldn't create file : " + file);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		writeln("<!DOCTYPE HTML PUBLIC \"-//W3C//DTD HTML 4.01//EN\" \"http://www.w3.org/TR/html4/strict.dtd\">");
		writeln("<html>");
	}
	

	public String get_filename() {
		return this.filename;
	}
	
	public void p(String s) {
		writeln("<p>" + s + "</p>");
	}

	public void br() {
		writeln("<br>");
	}
	
	public void newtable()  {
		in_table = true;
		write("<table>");
	}

	public void newtable(String prop)  {
		in_table = true;
		if (prop != null){
			write("<table " + prop + ">");
		} else {
			write("<table >");
		}
	}

	public void tableRow(ArrayList<String> s) {
		write("<tr>");
		for (String st :s) {
			write("<td>" + st + "</td>" );
		}
		writeln("</tr>");
	}
	
	public void tableRow(ArrayList<String> s, ArrayList<String> properties) {
		if (s.size() != properties.size()) {
		LB.error("Number of columns in properties and table values does not match");
		LB.error("Columns in data       : " + s.size());
		LB.error("Columns in properties : " + properties.size());
		LB.error(Utilities.ArrayListToString(s));
		LB.die();
	}
	write("<tr>");
	for (int i= 0; i < s.size(); i ++ ) {
		write("<td");
		String p = properties.get(i); 
		if (!p.equals("")) {
			write(" " + p);
		}
		write(">" + s.get(i) + "</td>" );
	}
	writeln("</tr>");
} 


	public void endtable() {
		writeln("</table>");
		in_table = false;
		//table_col = 0;
	}
	
	
	public void div_class(String className) {
		writeln("<div class=\"" + className + "\">");
	}
	
	public void div_id(String className) {
		writeln("<div id=\"" + className + "\">");
	}
	
	public void div_end() {
		writeln("</div>");
	}
	
	
	
	
	public void head(ArrayList<String> lines) {
		writeln("<head>");
		for (String s: lines) {
			writeln(s);
		}
		writeln("</head>");
		writeln("</body>");
	}
	
	public void head() {
		writeln("<head>");
		writeln("</head>");
		writeln("</body>");
	}
	
	public void head_fixed_width() {
		writeln("<head>");
		
		writeln("<style type=\"text/css\">\n" + 
				"  td {\n" + 
				"    vertical-align:top;\n" +
				"    font-family:sans-serif;\n" +
				"    font-size:60%;\n" +
				"    border-style:solid;\n" +
				"    border-width:1px;\n" +
				"  }\n" +
				"  table {\n" +
			    "    border-collapse:collapse;\n" +
			    "    border-width:1px;\n" +
			    "    border-color:black;\n" +
			    "    border-style:solid;\n" +
			    "    table-layout:fixed;\n" +
			    "    width:100%;\n" +			    
				"  }\n" +
				"  .header {\n" +
				"    font-weight:bold;\n" +
				"  }");
		writeln("</style>");

		
		writeln("</head>");
		writeln("</body>");
	}

	public void head_no_wrap() {
		writeln("<head>");
		
		writeln("<style type=\"text/css\">\n" + 
				"  td {\n" + 
				"    vertical-align:top;\n" +
				"    font-family:sans-serif;\n" +
				"    font-size:60%;\n" +
				"    border-style:none;\n" +
				"    border-width:0px;\n" +
				"  }\n" +
				"  table {\n" +
			    "    border-collapse:collapse;\n" +
			    "    border-width:0px;\n" +
			    "    border-color:black;\n" +
			    "    border-style:none;\n" +
			    "    table-layout:fixed;\n" +
			    "    font-family: 'Courier New', monospace;\n" +			    
				"  }\n" +
				//"  pre {font-family: 'Courier New', monospace;" +
				//"  }\n" + 
				"  p {white-space: nowrap;"+ 
				"  }\n"+  
				"  .header {\n" +
				"    font-weight:bold;\n" +
				"  }");
		writeln("</style>");

		
		writeln("</head>");
		writeln("</body>");
	}

	public void head_standard() {
		writeln("<head>");
		
		writeln("<style type=\"text/css\">\n" + 
				"  td {\n" + 
				"    vertical-align:top;\n" +
				"    font-family:sans-serif;\n" +
				"    font-size:60%;\n" +
				"    border-style:solid;\n" +
				"    border-width:1px;\n" +
				"  }\n" +
				"  table {\n" +
			    "    border-collapse:collapse;\n" +
			    "    border-width:1px;\n" +
			    "    border-color:black;\n" +
			    "    border-style:solid;\n" +
				"  }\n" +
				"  .header {\n" +
				"    font-weight:bold;\n" +
				"  }");
		writeln("</style>");

		
		writeln("</head>");
		writeln("</body>");
	}
	
	
	private void writeln(String str) {
		try {
			bw.write(str);
			bw.newLine();
		} catch (IOException io) {
			LB.warning("Could not write \"" + str + "\"  to file. - FileOut.writeln ");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
	}
	
	/**
	 * Should not be pubic - will modify this once other html elements have been migrated.
	 * @param str
	 */
	public void write(String str) {
		try {
			bw.write(str);
		} catch (IOException io) {
			LB.warning("Could not write \"" + str + "\"  to file - FileOut.write");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
	}
	
	public void close() {
		if (in_table) {
			LB.warning("Closing HTML file without completing table - forcing table closure at end of file.");
			endtable();
		}
		
		try {
			writeln("</body>");
			writeln("</html>");
			bw.close();
		} catch (IOException io) {
			LB.warning("Could not close buffered writer");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
	}
		
	public void flush(){
		try {
			bw.flush();
		} catch (IOException io) {
			LB.warning("Could not flush buffered writer");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
		
	}
	
	public void image(String url, String caption){
		writeln("<img src=\""+url + "\" alt=\"" + caption + "\"/>");	
	}

	public void svg(String url){
		writeln("<embed src=\"" + url + " type=\"image/svg+xml\" />");	
	}

	


}