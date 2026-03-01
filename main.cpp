#include <cstring>
#include <ctime>
#include <cstdlib>
#include <iomanip>
#include <list> 
#include <queue>
#include <math.h>
#include <assert.h>
#include <time.h>
#include <iostream.h>
#include <fstream>
#include <algorithm>
#include <VECTOR>
using namespace std;


void ReadCSVFileXG(const char* filename,double**& data,int& sample_number,int& feature_number,int*& class_label,double*& feature_label,vector<int> &num_class)
//小系统修改  读文件到数组中，文件为特征×样本，读出为特征×样本
{
	int r_row=0;
	int r_col=0;
	char *a;
	const int BUFFER_SIZE=8192;
	char buffer[BUFFER_SIZE];
	ifstream inn(filename);
	if(!inn) 
	{
		cout<<"File not found!"<<endl;
		exit(0);
	}
	inn.getline(buffer, BUFFER_SIZE );
    a = strtok( buffer,",");//分割字符串
	while (a!=NULL)
	{
		r_col++;
		a = strtok(NULL,",");		
	}
	sample_number=r_col-1;//第一列为ID号
	while (inn.getline(buffer,BUFFER_SIZE))
	{
		r_row++;
	}
	feature_number=r_row;
	inn.close();
	
	class_label=new int[sample_number];
	feature_label=new double[feature_number];
	data=new double*[feature_number];
	for (int i=0;i<feature_number;i++)
		data[i]=new double[sample_number];
	
	ifstream fin(filename);
	fin.getline(buffer,BUFFER_SIZE);
	a = strtok( buffer,",");
	int i_class=0;
	while (a = strtok( NULL,","))
		class_label[i_class++]=atoi(a);//将字符串转换为浮点数
	int i_feature=0;
	while (fin.getline(buffer,BUFFER_SIZE))
	{
		//	cout<<i_feature<<" : "<<buffer<<endl;
		a = strtok( buffer,",");
		feature_label[i_feature]=atof(a);
		int i=0;
		while (a=strtok(NULL,","))
			data[i_feature][i++]=atof(a);
		i_feature++;
	}
	fin.close();
	i_class=class_label[0];
	int sum=1;
	for(int j=1;j<sample_number;j++)
	{
        if (i_class!=class_label[j])
        {
			num_class.push_back(sum);
			sum=1;
			i_class=class_label[j];
        }
		else
			sum++;
	}
	num_class.push_back(sum);
	
}

double Calculate_Coeffient(vector<double> dataX,vector<double> dataY,vector<int> num_class)
{
	double ave1=0, g_number1=0, g_number2=0,p_c1=0,p_c2=0;
	int t;
	for(t=0;t<num_class[0];t++)
	{
		ave1+=dataX[t];
	}
	for(t=0;t<num_class[1];t++)
	{
		ave1+=dataY[t];
	}
	ave1/=(num_class[0] + num_class[1]);
    for (t=0;t<num_class[0];t++)
    {
		if (dataX[t]<ave1)
		{
			g_number1++;
		}
    }
	for (t=0;t<num_class[1];t++)
	{
		if (dataY[t]<ave1)
		{
			g_number2++;
		}
	}
	p_c1=g_number1/num_class[0];
	p_c2=g_number2/num_class[1];

    return p_c1-p_c2;
	
}
double log_ab(double a,double b)
{
	return log(a+0.0001)/log(b);
}

void Pearson(double **data,int sample_number,int feature_number,int *class_label,double *feature_label,vector<int> num_class)
{

	int i,j,num=0;
	vector<double> ratio1;
    vector<double> ratio2;
	double threshold=0.6;
	ofstream pea_file("Net.csv");
	pea_file<<"NO.1"<<","<<"NO.2"<<","<<"Score"<<endl;
	for (i=0;i<feature_number-1;i++)
	{
		for (j=i+1;j<feature_number;j++)
		{
			

			/////////////////////////////////////////////////////
           
	        double sum_1=0,sum_2=0,sd1=0,sd2=0,ai,bj;
//	int temp;

	//在K个样本中：g_number1为类标为1的样本中，第i个gene小于第j个基因的个数
//	double p_c1,p_c2,p_c3,p_c4;
        	for (int k=0;k<sample_number;k++)
			{
		
		
			sum_1+=data[i][k];//the ave 0f i 
			sum_2+=data[j][k];//the ave 0f j 
	
			}
        	sum_1=sum_1/sample_number;
	        sum_2=sum_2/sample_number;
            for ( k=0;k<sample_number;k++)
			{
	        	sd1=sd1+(data[i][k]-sum_1)*(data[i][k]-sum_1);
		        sd2=sd2+(data[j][k]-sum_2)*(data[j][k]-sum_2);
			}
	        sd1=sqrt(sd1/(sample_number-1));
	        sd2=sqrt(sd2/(sample_number-1));
	
	        ai=sum_1+1.732*sd1;
        	bj=sum_2+1.732*sd2;
	
            double f11=0.0,f12=0.0,f13=0.0,f14=0.0,f21=0.0,f22=0.0,f23=0.0,f24=0.0;
            for (k=0;k<sample_number;k++)
			{

	        	if (k<num_class[0])
				{
		        	if (data[i][k]>=data[j][k]&&(data[i][k]<-ai*data[j][k]/bj+ai))
					{
                        f11++;
					}
			        if (data[i][k]>=data[j][k]&&(data[i][k]>=-ai*data[j][k]/bj+ai))
					{
				        f12++;
					}
			        if (data[i][k]<data[j][k]&&(data[i][k]>=-ai*data[j][k]/bj+ai))
					{
				        f13++;
					}
		        	if (data[i][k]<data[j][k]&&(data[i][k]<-ai*data[j][k]/bj+ai))
					{
				        f14++;
					}
				}
               else
			   {
			        if (data[i][k]>=data[j][k]&&(data[i][k]<-ai*data[j][k]/bj+ai))
					{
				        f21++;
					}
			        if (data[i][k]>=data[j][k]&&(data[i][k]>=-ai*data[j][k]/bj+ai))
					{
				        f22++;
					}
			        if (data[i][k]<data[j][k]&&(data[i][k]>=-ai*data[j][k]/bj+ai))
					{
				        f23++;
					}
		        	if (data[i][k]<data[j][k]&&(data[i][k]<-ai*data[j][k]/bj+ai))
					{
			        	f24++;
					}
			   }

			}
    	double Chor_row_max=0.0, Chor_col_max=0.0, Chor_row=0.0, Chor_col=0.0,Cmax=0.0,C=0.0,RSver=0.0;


	//Vertical
//    Chor_row_max=samples_train[i].size()*log_ab(4,2);
	   Chor_col_max=-num_class[0]*log_ab(num_class[0]/(sample_number+0.0001),2)-num_class[1]*log_ab(num_class[1]/(sample_number+0.0001),2);
//	Cmax=Chor_col_max+Chor_row_max;
//    Chor_row=-f11*log_ab(f11/number_1,2)-f12*log_ab(f12/number_1,2)-f13*log_ab(f13/number_1,2)-f14*log_ab(f14/number_1,2)-f21*log_ab(f21/number_2,2)-f22*log_ab(f22/number_2,2)-f23*log_ab(f23/number_2,2)-f24*log_ab(f24/number_2,2);
       Chor_col=-f11*log_ab(f11/(f11+f21+0.0001),2)-f21*log_ab(f21/(f11+f21+0.0001),2)-f12*log_ab(f12/(f12+f22+0.0001),2)-f22*log_ab(f22/(f12+f22+0.0001),2)-f13*log_ab(f13/(f13+f23+0.0001),2)-f23*log_ab(f23/(f13+f23+0.0001),2)-f14*log_ab(f14/(f14+f24+0.0001),2)-f24*log_ab(f24/(f14+f24+0.0001),2);
 //   C=Chor_col+Chor_row;
    	RSver=(Chor_col_max-Chor_col)/Chor_col_max;

	     if(RSver>=threshold)
		 {
	    	pea_file<<i+1<<","<<j+1<<","<<RSver<<endl;
		
		
		 }
	
		}
	}
			/////////////////////////////////////////////////////////
			
			
	pea_file.close();
	
}


void main()
{
	double** data=NULL;
    int sample_number=0;
	int feature_number=0;
	int* class_label=NULL;
   	double * feature_label=NULL;
	vector<int> num_class;
    ReadCSVFileXG("HCC input example.csv",data,sample_number,feature_number,class_label,feature_label,num_class);
	Pearson(data,sample_number,feature_number,class_label,feature_label,num_class);
	
}