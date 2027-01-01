#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-33.05331,227.8704,187.3021);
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
   
   Double_t g_avg_et_cent2_fx1043[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent2_fy1043[8] = { 0.8238025, 3.259165, 9.721786, 24.18875, 45.00441, 72.16937, 105.8401, 135.6033 };
   Double_t g_avg_et_cent2_fex1043[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent2_fey1043[8] = { 0.0005182366, 0.002064047, 0.00620024, 0.0155527, 0.02920206, 0.04725244, 0.06972083, 0.08992614 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent2_fx1043,g_avg_et_cent2_fy1043,g_avg_et_cent2_fex1043,g_avg_et_cent2_fey1043);
   gre->SetName("g_avg_et_cent2");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent21043 = new TH1F("Graph_g_avg_et_cent21043","Graph",100,0,185.8);
   Graph_g_avg_et_cent21043->SetMinimum(0);
   Graph_g_avg_et_cent21043->SetMaximum(176.2843);
   Graph_g_avg_et_cent21043->SetDirectory(nullptr);
   Graph_g_avg_et_cent21043->SetStats(0);
   Graph_g_avg_et_cent21043->SetLineWidth(2);
   Graph_g_avg_et_cent21043->SetMarkerStyle(20);
   Graph_g_avg_et_cent21043->SetMarkerSize(1.2);
   Graph_g_avg_et_cent21043->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent21043->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent21043->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent21043->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent21043->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent21043->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent21043->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent21043->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent21043->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent21043->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent21043->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent21043->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent21043->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent21043->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent21043->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent21043->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent21043->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent21043->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent21043->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent21043->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent21043);
   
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
      tex = new TLatex(0.19,0.75,"4-6%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
