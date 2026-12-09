using System;
using System.IO;
using System.Diagnostics;
using System.Reflection;
using System.Security.Cryptography;
using System.Text;
using System.Threading;
using System.Windows.Forms;

[assembly: AssemblyTitle("RietVLM")]
[assembly: AssemblyProduct("RietVLM 1.0")]
[assembly: AssemblyVersion("1.0.0.0")]
[assembly: AssemblyFileVersion("1.0.0.0")]

internal static class Launcher
{
    private const string ProductTitle = "RietVLM 1.0";

    [STAThread]
    private static int Main(string[] args)
    {
        string root = AppDomain.CurrentDomain.BaseDirectory;
        string bundled = Path.Combine(root, "runtime");
        bool portable = Directory.Exists(bundled);
        string configured = Environment.GetEnvironmentVariable("GSASII_PYTHON");
        string python = portable ? Path.Combine(bundled, "pythonw.exe")
            : String.IsNullOrWhiteSpace(configured) ? @"D:\GSASII\pythonw.exe" : configured.Trim();
        string script = Path.Combine(root, "desktop.py");
        bool smoke = args.Length == 1 && args[0] == "--smoke-test";

        try
        {
            if (!File.Exists(python))
                throw new FileNotFoundException(portable ? "包内 Python 缺失，请重新解压完整包。"
                    : "请将 GSASII_PYTHON 设置为 GSAS-II 环境中 Python 的完整路径。", python);
            if (!File.Exists(script))
                throw new FileNotFoundException("请将 RietVLM.exe 与程序的 Python 文件放在同一目录。", script);

            if (portable) PreparePortable(root, bundled);
            var info = PythonStart(root, python, script, smoke ? " --smoke-test" : "", portable);
            using (var process = Process.Start(info))
            {
                if (!smoke) return 0;
                process.WaitForExit();
                return process.ExitCode;
            }
        }
        catch (Exception e)
        {
            if (smoke) Console.Error.WriteLine(e.Message);
            if (!smoke) MessageBox.Show(e.Message, ProductTitle, MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 1;
        }
    }

    private static ProcessStartInfo PythonStart(string root, string python, string script, string tail, bool portable)
    {
        string prefix = Path.GetDirectoryName(Path.GetFullPath(python));
        var info = new ProcessStartInfo(python, (portable ? "-E -s " : "") + "\"" + script + "\"" + tail);
        info.WorkingDirectory = root;
        info.UseShellExecute = false;
        info.CreateNoWindow = true;
        string inheritedPath = Environment.GetEnvironmentVariable("PATH");
        if (portable)
        {
            string windows = Environment.GetFolderPath(Environment.SpecialFolder.Windows);
            inheritedPath = String.Join(";", Environment.SystemDirectory, windows);
            info.EnvironmentVariables.Remove("PYTHONHOME");
            info.EnvironmentVariables.Remove("PYTHONPATH");
            info.EnvironmentVariables.Remove("TCL_LIBRARY");
            info.EnvironmentVariables.Remove("TK_LIBRARY");
            info.EnvironmentVariables["PYTHONNOUSERSITE"] = "1";
            info.EnvironmentVariables["GSASII_PYTHON"] = Path.Combine(prefix, "python.exe");
            info.EnvironmentVariables["GSASII_SOURCE"] = Path.Combine(root, "vendor", "GSAS-II");
        }
        info.EnvironmentVariables["PATH"] = String.Join(";", prefix, Path.Combine(prefix, "Library", "bin"),
            Path.Combine(prefix, "Scripts"), inheritedPath);
        return info;
    }

    private static void PreparePortable(string root, string runtime)
    {
        string mutexName;
        using (var sha = SHA256.Create())
            mutexName = "RietVLM-" + BitConverter.ToString(sha.ComputeHash(Encoding.UTF8.GetBytes(runtime.ToUpperInvariant())));
        using (var mutex = new Mutex(false, "Local\\" + mutexName))
        {
            bool locked;
            try { locked = mutex.WaitOne(TimeSpan.FromMinutes(2)); }
            catch (AbandonedMutexException) { locked = true; }
            if (!locked) throw new IOException("运行时正在初始化，请稍后重新打开。");
            try
            {
                var info = PythonStart(root, Path.Combine(runtime, "python.exe"),
                    Path.Combine(root, "prepare_runtime.py"), "", true);
                info.RedirectStandardOutput = true;
                info.RedirectStandardError = true;
                info.EnvironmentVariables["PYTHONIOENCODING"] = "utf-8";
                info.StandardOutputEncoding = Encoding.UTF8;
                info.StandardErrorEncoding = Encoding.UTF8;
                using (var process = Process.Start(info))
                {
                    var outputTask = process.StandardOutput.ReadToEndAsync();
                    var errorTask = process.StandardError.ReadToEndAsync();
                    process.WaitForExit();
                    if (process.ExitCode != 0)
                        throw new IOException("包内运行时初始化失败。\r\n" + errorTask.Result.Trim() + "\r\n" + outputTask.Result.Trim());
                }
            }
            finally { mutex.ReleaseMutex(); }
        }
    }
}
