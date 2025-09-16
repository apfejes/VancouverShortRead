package src.lib.ioInterfaces;

import java.io.BufferedWriter;
import java.io.FileNotFoundException;
import java.io.FileOutputStream;
import java.io.FileWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.util.zip.GZIPOutputStream;


/**
 * @version $Revision: 3204 $
 * @author 
 */
public class FileOut {
	
	
	/**
	 * Killer information:  Unlike Wig files, Bed files are Zero based!!!!!
	 */
	
	private static boolean display_version = true;
	private BufferedWriter bw;
	private Log_Buffer LB;
	
	private String filename;
	
	
	/**
	 * 
	 * @param log_file
	 * @param file
	 *            File name 
	 * @param gzip
	 *            Set to true to gzip file during creation. However, the .gz end
	 *            will not be appended - use .gz in the name of the file if this
	 *            is set to true.
	 */
	public FileOut(Log_Buffer log_file, String file, boolean gzip) {
		LB = log_file;
		filename = file;
		if (display_version) {
			LB.Version("FileOut", "$Revision: 3204 $");
			display_version = false;
		}
		if (!gzip ) {
			try {
				bw = new BufferedWriter(new FileWriter(filename));
			} catch (IOException io) {
				LB.error("Couldn't create file : " + filename);
				LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
				LB.die();
			}
		} else {
			try {
				bw = new BufferedWriter(new OutputStreamWriter
						(new GZIPOutputStream(new FileOutputStream(filename))));
			} catch (FileNotFoundException E) {
				LB.error("File Not Found : " + filename);
				LB.die();
			} catch (IOException io) {
				LB.error("Couldn't create file : " + file);
				LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
				LB.die();
			}
		}
	}
	

	public String get_filename() {
		return this.filename;
	}
	
	
	public void writeln(String str) {
		try {
			bw.write(str);
			bw.newLine();
		} catch (IOException io) {
			LB.warning("Could not write \"" + str + "\"  to file. - FileOut.writeln ");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
	}
	
	public void write(String str) {
		try {
			bw.write(str);
		} catch (IOException io) {
			LB.warning("Could not write \"" + str + "\"  to file - FileOut.write");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
	}
	
	public void close() {
		try {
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
	
	
		
	
}