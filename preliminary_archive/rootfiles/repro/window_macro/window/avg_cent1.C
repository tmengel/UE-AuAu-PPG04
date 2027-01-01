#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-35.46444,227.8704,200.9652);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent1_fx1042[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent1_fy1042[8] = { 0.883475, 3.495536, 10.42751, 25.94784, 48.27891, 77.42679, 113.5563, 145.4951 };
   Double_t g_avg_et_cent1_fex1042[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent1_fey1042[8] = { 0.0004967224, 0.001978921, 0.005947013, 0.01494362, 0.02807111, 0.04546181, 0.0670719, 0.0864827 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent1_fx1042,g_avg_et_cent1_fy1042,g_avg_et_cent1_fex1042,g_avg_et_cent1_fey1042);
   gre->SetName("g_avg_et_cent1");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent11042 = new TH1F("Graph_g_avg_et_cent11042","Graph",100,0,185.8);
   Graph_g_avg_et_cent11042->SetMinimum(0);
   Graph_g_avg_et_cent11042->SetMaximum(189.1437);
   Graph_g_avg_et_cent11042->SetDirectory(nullptr);
   Graph_g_avg_et_cent11042->SetStats(0);
   Graph_g_avg_et_cent11042->SetLineWidth(2);
   Graph_g_avg_et_cent11042->SetMarkerStyle(20);
   Graph_g_avg_et_cent11042->SetMarkerSize(1.2);
   Graph_g_avg_et_cent11042->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent11042->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent11042->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent11042->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent11042->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent11042->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent11042->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent11042->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent11042->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent11042->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent11042->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent11042->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent11042->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent11042->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent11042->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent11042->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent11042->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent11042->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent11042->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent11042->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent11042);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"2-4%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
