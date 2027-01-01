#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1749975,225.6143,9916529);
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
   
   Double_t g_avg_et2_cent1_fx1122[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent1_fy1122[8] = { 1705.506, 20131.87, 303571.1, 1561128, 4329922, 8484731, 1.322838e+07, 7790092 };
   Double_t g_avg_et2_cent1_fex1122[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent1_fey1122[8] = { 1.634438, 21.2914, 334.0126, 1754.622, 4937.657, 9806, 15441.14, 9192.225 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent1_fx1122,g_avg_et2_cent1_fy1122,g_avg_et2_cent1_fex1122,g_avg_et2_cent1_fey1122);
   gre->SetName("g_avg_et2_cent1");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent11122 = new TH1F("Graph_g_avg_et2_cent11122","Graph",100,0,185.8);
   Graph_g_avg_et2_cent11122->SetMinimum(1);
   Graph_g_avg_et2_cent11122->SetMaximum(9333204);
   Graph_g_avg_et2_cent11122->SetDirectory(nullptr);
   Graph_g_avg_et2_cent11122->SetStats(0);
   Graph_g_avg_et2_cent11122->SetLineWidth(2);
   Graph_g_avg_et2_cent11122->SetMarkerStyle(20);
   Graph_g_avg_et2_cent11122->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent11122->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent11122->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent11122->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent11122->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent11122->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent11122->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent11122->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent11122->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent11122->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent11122->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent11122->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent11122->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent11122->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent11122->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent11122->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent11122->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent11122->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent11122->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent11122->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent11122);
   
   gre->Draw("apl");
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
