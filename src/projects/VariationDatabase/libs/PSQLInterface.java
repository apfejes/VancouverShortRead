package src.projects.VariationDatabase.libs;


import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;

import java.util.Hashtable;

import org.postgresql.PGConnection;
import org.postgresql.copy.CopyManager;

import src.lib.Error_handling.PSQLInterfaceException;
import src.lib.ioInterfaces.Log_Buffer;

/**
 * @version $Revision: 3668 $
 * @author 
 */
public class PSQLInterface {

	private static final int MAX_FETCH_ROW = 100000;
	private static Log_Buffer LB;
	private static boolean display_version = true;

	private boolean initialized;
	private Connection PSQLInterface2;
	
	private static Hashtable<String, String> Variables = new Hashtable<String, String>();

	/* Information on the psql driver
	 * http://jdbc.postgresql.org/documentation/84/index.html
	 */
	
	public void destroy() {
		try {
			if (initialized && PSQLInterface2 != null && !PSQLInterface2.isClosed()) {
				PSQLInterface2.close();
			}
		} catch (SQLException sqle) {
			LB.error(sqle.getMessage());
		}
		PSQLInterface2 = null;
		initialized = false;
	}

	public void setAutoCommit (boolean flag) {
		try {
			PSQLInterface2.setAutoCommit(flag);
		} catch (SQLException e) {
			LB.error("Cannot set autocommit flag");
			LB.die();
		}
	}
	
	/**
	 * 
	 * @return
	 */
	private static String get_sql_connect_string() {
		String sql_con = "jdbc:postgresql://";
		sql_con += Variables.get("host") + ":"; 
		sql_con += Variables.get("port") + "/"; 
		sql_con += Variables.get("dbName") + "?user="; 
		sql_con += Variables.get("user") + "&password=";
		sql_con += Variables.get("password");
		return sql_con;
	}
	

	public PSQLInterface(Log_Buffer logbuffer, String const_file, String database) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("PSQLInterface", "$Revision: 3668 $");
			display_version = false;
		}
		get_ext_constants(const_file, database);
		String sql_con = get_sql_connect_string();
		try {
			Class.forName("org.postgresql.Driver").newInstance();	
		} catch (IllegalAccessException iae) {
			LB.error("Failed to load psql jdbc driver");
			LB.error("Message thrown by Java environment (may be null):" + iae.getMessage());
			LB.die();	
		} catch (InstantiationException ie) {
			LB.error("Failed to instantiate psql jdbc driver");
			LB.error("Message thrown by Java environment (may be null):" + ie.getMessage());
			LB.die();	
		} catch (ClassNotFoundException cnfe) {
			LB.error("Could not find psql jdbc driver class");
			LB.error("Message thrown by Java environment (may be null):" + cnfe.getMessage());
			LB.die();	
		}
		try {
			PSQLInterface2 =  DriverManager.getConnection(sql_con);
		} catch (SQLException ex) {	
			PSQLutils.handle_exception(ex, "DriverManager.getConnection - PSQLInterface");
		}
		initialized = true;
		LB.notice("Successfully connected to database " + Variables.get("dbName") + " as user "
				+ Variables.get("user"));
	}
	
	
	/**
	 * Use this for select; 
	 * @param s
	 * @return
	 * @throws PSQLInterfaceException
	 */
	public int run_query(String s) throws PSQLInterfaceException {
		if (!initialized) {
			throw new PSQLInterfaceException("attempted to use insert_SNPs without initializing interface - run query");
		}
		return run_query_private(s);
	}
	
	/**
	 * Use this for Insert, update and delete 
	 * @param s
	 * @return
	 */
	public int run_query_private(String s) {
		int r = 0;
		try {
			Statement s_1 = PSQLInterface2.createStatement(ResultSet.TYPE_SCROLL_INSENSITIVE,
				ResultSet.CONCUR_UPDATABLE);
			r = s_1.executeUpdate(s);
			s_1.close();
		} catch (SQLException se) {
			PSQLutils.handle_exception(se, "Broken SQL: " + s);
		}
		return r;
	}
	
	
	
	/**
	 * Use this for Insert, update and delete 
	 * @param param
	 * @return
	 */
	public int run_vacuum_private(String param) {
		int r = 0;
		try {
			Statement s_1 = PSQLInterface2.createStatement();
			r = s_1.executeUpdate("vacuum " + param);
			s_1.close();
		} catch (SQLException se) {
			PSQLutils.handle_exception(se, "Broken SQL: " + "vacuum " + param);
		}
		return r;
	}
	
	

	/**
	 * Use this for large select; 
	 * @param s
	 * @return
	 * @throws PSQLInterfaceException
	 */
	public ResultSet run_select_large_query(String s) throws PSQLInterfaceException {
		if (!initialized) {
			throw new PSQLInterfaceException("attempted to use insert_SNPs without initializing interface - run large query");
		}
		return run_select_large_query_private(s);
	}

	/**
	 * Use this for large select; 
	 * @param s
	 * 
	 * @return
	 */ 
	private ResultSet run_select_large_query_private(String s) {
		try {
			PSQLInterface2.setAutoCommit(false);
		} catch (SQLException e) {
			// ESCA-JAVA0265: ignore printStackTrace - this is used for debugging only.
			e.printStackTrace();
			return null;
		}
		ResultSet r = null;
		try {
			Statement s_1 = PSQLInterface2.createStatement(ResultSet.TYPE_FORWARD_ONLY,
				ResultSet.CONCUR_READ_ONLY);
			LB.debug("MAX_FETCH_ROW:"+MAX_FETCH_ROW);
			s_1.setFetchSize(MAX_FETCH_ROW);
			r = s_1.executeQuery(s);
		} catch (SQLException se) {
			PSQLutils.handle_exception(se, "createStatement for : " + s);
		}
		return r;
	}	

	/**
	 * Use this for select; 
	 * @param s
	 * @return
	 * @throws PSQLInterfaceException
	 */
	public ResultSet run_select(String s) throws PSQLInterfaceException {
		if (!initialized) {
			throw new PSQLInterfaceException("attempted to use insert_SNPs without initializing interface - run select");
		}
		return run_select_private(s);
	}
	
	/**
	 * Use this for select; 
	 * @param s
	 * @return
	 */ 
	private ResultSet run_select_private(String s) {
		
		ResultSet r = null;
		try {
			Statement s_1 = PSQLInterface2.createStatement(ResultSet.TYPE_SCROLL_INSENSITIVE,
				ResultSet.CONCUR_READ_ONLY);
			r = s_1.executeQuery(s);
		} catch (SQLException se) {
			PSQLutils.handle_exception(se, "createStatement for : " + s);
		}
		return r;
	}	
	
	
	
		///****************** Prepared Statements ************************************/
	
	private PreparedStatement create_PS_private(String s) {
		PreparedStatement ps = null;
		try {
			ps = PSQLInterface2.prepareStatement(s, ResultSet.TYPE_SCROLL_INSENSITIVE,
				ResultSet.CONCUR_READ_ONLY);
			//ps = PSQLInterface2.prepareStatement(s, PreparedStatement.RETURN_GENERATED_KEYS);

		} catch (SQLException se) {
			PSQLutils.handle_exception(se, "prepareStatement for : " + s);
		}
		return ps;
	}
	
	public PreparedStatement create_PS(String s) throws PSQLInterfaceException {
		if (!initialized) {
			throw new PSQLInterfaceException("attempted to use insert_SNPs without initializing interface - create_PS");
		}
		return create_PS_private(s);
	}
	
	
		///********************* Functions for retrieving information **********************/
 	
	public void get_ext_constants(String file, String database) {	
		BufferedReader br = null;
		String line = "";
		try {													//open file
			br = new BufferedReader(new FileReader(file));
		} catch (FileNotFoundException fnf) {
			LB.error("Could not find file: " + file);
			LB.die();
		}
		assert (br != null);
		
		try {													//find Connection section in file
			while (!line.trim().equalsIgnoreCase("[" + database + "]")) {
				line = br.readLine();
				if (!br.ready()) {
					LB.error("Database name \"" + database + "\" was not found in your psql file " + file);
					LB.error("Please check that you have given the correct name of " +
							"the database, as shown in the section header, eg \"[SNP_Database_hg18]\".");
					LB.die();
				}
			}
			line = br.readLine().trim();
			while (!line.startsWith("[") && (br.ready())) {  	//iterate until line starts with "[" or end of file
				if (!line.startsWith("#") && line.trim().length() > 0 ) {
					String[] st = line.split("=");
					if (st.length == 1) {
						LB.error("Entry for line \"" + st[0] + "\" in the " + database + 
								" section of the PSQL config file is blank.  Halting.");
						LB.die();
					}
					Variables.put(st[0], st[1]);
				}
				line = br.readLine(); 
			}
			br.close();
				
		} catch (IOException io) {
			LB.error("Error while reading constants. line = " + line);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}	
	}

	public CopyManager getCopyAPI() {
		try {
			return ((PGConnection)PSQLInterface2).getCopyAPI();
		} catch (SQLException e) {
			LB.error("cannot intiate a copy API");
			LB.die();
			return null;
		}
	}

	
}

