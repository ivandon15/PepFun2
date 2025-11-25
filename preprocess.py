import os
import re
import pickle as pkl
from tqdm import tqdm
from pymol import cmd
from rdkit import Chem
from rdkit.Geometry import Point3D
import urllib.request
import gzip
import shutil

# ==========================================
# 全局配置
# ==========================================
# 关键修复：设置 RDKit 在 pickle 时保存所有属性（包括原子级别的自定义属性 atom_name）
Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)

# ==========================================
# 功能函数定义
# ==========================================

def download_ccd_cif(target_dir):
    """
    下载并解压 components.cif.gz 到指定目录
    """
    url = "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz"
    if not os.path.exists(target_dir):
        os.makedirs(target_dir)
        
    cif_filename = "components.cif"
    cif_path = os.path.join(target_dir, cif_filename)
    gz_path = os.path.join(target_dir, cif_filename + ".gz")
    
    if os.path.exists(cif_path):
        print(f"检测到 CIF 文件已存在: {cif_path}，跳过下载。")
        return cif_path
        
    print(f"正在从 {url} 下载...")
    try:
        urllib.request.urlretrieve(url, gz_path)
        print("下载完成，正在解压...")
        
        with gzip.open(gz_path, 'rb') as f_in:
            with open(cif_path, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
                
        print(f"解压完成: {cif_path}")
        if os.path.exists(gz_path):
            os.remove(gz_path)
        return cif_path
    except Exception as e:
        print(f"下载或解压出错: {e}")
        return None


def manual_split_cif(input_path, output_dir="split_cifs_manual"):
    """
    手动基于文本行拆分 CIF 文件。
    原理：CIF 文件中每个数据块以 'data_<BlockName>' 开头。
    """
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        print(f"创建输出目录: {output_dir}")

    current_out_file = None
    block_count = 0
    
    print(f"正在读取文件: {input_path} ...")

    try:
        with open(input_path, 'r', encoding='utf-8') as f_in:
            for line in f_in:
                # 1. 检测新的数据块起始标志
                # CIF 规范不区分大小写，但通常是 data_ 开头
                if line.strip().lower().startswith("data_"):
                    
                    # 如果上一个文件还没关，先关掉
                    if current_out_file:
                        current_out_file.close()
                    
                    # 2. 提取块名称作为文件名
                    # 获取 data_ 后面的字符串，去掉多余空白
                    raw_name = line.strip()[5:].strip()
                    # 清理文件名中的非法字符 (比如 / \ : 等)
                    safe_name = re.sub(r'[\\/*?:"<>|]', "_", raw_name)
                    
                    # 如果名字为空，用数字代替
                    if not safe_name:
                        safe_name = f"structure_{block_count}"
                    
                    filename = f"{safe_name}.cif"
                    output_path = os.path.join(output_dir, filename)
                    
                    # 打开新文件准备写入
                    current_out_file = open(output_path, 'w', encoding='utf-8')
                    block_count += 1
                    
                    # 打印进度（每处理1000个打印一次，避免刷屏）
                    if block_count % 1000 == 0:
                        print(f"已拆分 {block_count} 个结构...")

                # 3. 写入内容
                # 只有当我们已经在一个块里的时候才写入
                if current_out_file:
                    current_out_file.write(line)

        # 循环结束后，关闭最后一个文件
        if current_out_file:
            current_out_file.close()

        print(f"--- 拆分完成！共生成 {block_count} 个 CIF 文件 ---")
        print(f"文件保存在: {output_dir}")
        
        return output_dir

    except FileNotFoundError:
        print(f"错误: 找不到文件 {input_path}")
        return None
    except Exception as e:
        print(f"发生未知错误: {e}")
        return None


def cif_to_rdkit_mol(cif_path, object_name="mol_temp"):
    """
    使用 PyMOL 读取 CIF，提取原子和键信息，构建 RDKit Mol 对象。
    """
    # 1. PyMOL 初始化与加载
    cmd.reinitialize()
    # quiet=1 防止 PyMOL 在控制台输出大量加载信息
    cmd.load(cif_path, object_name, quiet=1)
    
    # 获取 ChemPy 模型对象
    model = cmd.get_model(object_name)

    atoms = model.atom
    bonds = model.bond

    # 2. RDKit 构建 Editable Mol (RWMol)
    rwmol = Chem.RWMol()
    atom_idx_map = {}
    
    # 3. 添加原子
    # 注意：在添加 Conformer 之前需要先知道原子数量
    conformer = Chem.Conformer(len(atoms))

    for i, atom in enumerate(atoms):
        # 处理原子符号
        rd_atom = Chem.Atom(atom.symbol)
        # 设置 atom_name
        rd_atom.SetProp("atom_name", atom.name)
        
        idx = rwmol.AddAtom(rd_atom)
        atom_idx_map[i] = idx # 映射 PyMOL index -> RDKit index

        # 设置坐标
        pos = atom.coord
        conformer.SetAtomPosition(idx, Point3D(pos[0], pos[1], pos[2]))

    # 4. 添加键
    for bond in bonds:
        i1, i2 = bond.index
        rd_i1 = atom_idx_map.get(i1)
        rd_i2 = atom_idx_map.get(i2)
        
        if rd_i1 is None or rd_i2 is None:
            continue

        # 映射键级
        order = bond.order
        if order == 1:
            bond_type = Chem.BondType.SINGLE
        elif order == 2:
            bond_type = Chem.BondType.DOUBLE
        elif order == 3:
            bond_type = Chem.BondType.TRIPLE
        elif order == 4: # PyMOL 的芳香键标记
            bond_type = Chem.BondType.AROMATIC
        else:
            bond_type = Chem.BondType.SINGLE # 默认回退
        
        rwmol.AddBond(rd_i1, rd_i2, bond_type)

    # 5. 封装修整
    mol = rwmol.GetMol()
    mol.AddConformer(conformer)
    
    # 清理 PyMOL 内部状态
    cmd.delete(object_name)
    
    return mol


def process_folder(folder_path, output_pkl):
    """
    遍历文件夹中的 CIF 文件并转换为 RDKit 分子对象，最后保存为 pickle。
    """
    print("--- 开始转换为 RDKit Mol 对象 ---")
    mol_dict = {}
    
    if not os.path.exists(folder_path):
        print(f"错误: 文件夹 {folder_path} 不存在")
        return

    # 获取所有 .cif 文件
    files = [f for f in os.listdir(folder_path) if f.endswith('.cif')]
    
    for sub_file in tqdm(files):
        try:
            mol = cif_to_rdkit_mol(os.path.join(folder_path, sub_file))
            
            # 做一步简单的清理（Sanitization），保证化学性质合理
            try:
                Chem.SanitizeMol(mol)
            except ValueError:
                # print(f"警告: 文件 {sub_file} 的 Sanitization 失败，可能存在价态错误，保留原始对象。")
                pass

            mol_dict[sub_file.replace(".cif", "")] = mol
        except Exception as e:
            print(f"处理文件 {sub_file} 时出错: {e}")
            
    with open(output_pkl, "wb") as f:
        pkl.dump(mol_dict, f)
        
    print(f"--- 转换完成！共处理 {len(mol_dict)} 个分子对象 ---")
    print(f"结果已保存至: {output_pkl}")


# ==========================================
# 主程序入口
# ==========================================
if __name__ == "__main__":
    # 用户指定安装路径 (数据库根目录)
    INSTALL_DIR = "/data/CADD/AIDD/database"
    OUTPUT_PKL = "ccd_rdkit_mols.pkl"
    
    # 1. 自动下载 (如果不存在)
    INPUT_CIF = download_ccd_cif(INSTALL_DIR)
    
    if INPUT_CIF:
        # 2. 配置拆分目录
        CCD_FOLDER = os.path.join(INSTALL_DIR, "split_CCD")
        
        # 3. 执行拆分
        CCD_FOLDER = manual_split_cif(INPUT_CIF, CCD_FOLDER)
        
        # 4. 执行转换
        if CCD_FOLDER:
            process_folder(CCD_FOLDER, OUTPUT_PKL)