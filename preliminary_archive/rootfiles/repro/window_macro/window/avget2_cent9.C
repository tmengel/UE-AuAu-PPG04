#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent9()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-520387.3,225.6143,2948868);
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
   
   Double_t g_avg_et2_cent9_fx1130[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent9_fy1130[8] = { 637.3141, 6558.32, 93550.88, 470356.2, 1293271, 2523096, 3925688, 2310178 };
   Double_t g_avg_et2_cent9_fex1130[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent9_fey1130[8] = { 0.8023356, 9.463046, 143.5649, 744.2464, 2083.297, 4122.608, 6472.444, 3846.686 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent9_fx1130,g_avg_et2_cent9_fy1130,g_avg_et2_cent9_fex1130,g_avg_et2_cent9_fey1130);
   gre->SetName("g_avg_et2_cent9");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent91130 = new TH1F("Graph_g_avg_et2_cent91130","Graph",100,0,185.8);
   Graph_g_avg_et2_cent91130->SetMinimum(1);
   Graph_g_avg_et2_cent91130->SetMaximum(2775405);
   Graph_g_avg_et2_cent91130->SetDirectory(nullptr);
   Graph_g_avg_et2_cent91130->SetStats(0);
   Graph_g_avg_et2_cent91130->SetLineWidth(2);
   Graph_g_avg_et2_cent91130->SetMarkerStyle(20);
   Graph_g_avg_et2_cent91130->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent91130->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent91130->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent91130->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent91130->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent91130->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent91130->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent91130->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent91130->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent91130->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent91130->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent91130->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent91130->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent91130->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent91130->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent91130->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent91130->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent91130->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent91130->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent91130->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent91130);
   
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
      tex = new TLatex(0.19,0.75,"18-20%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
